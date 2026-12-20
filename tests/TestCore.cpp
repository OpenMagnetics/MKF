#include <source_location>
#include "constructive_models/Core.h"
#include "constructive_models/CorePiece.h"
#include <limits>
#include "constructive_models/Coil.h"
#include "constructive_models/Magnetic.h"
#include "TestingUtils.h"
#include "support/Utils.h"
#include "support/Painter.h"
#include "support/Settings.h"
#include "physical_models/MagnetizingInductance.h"
#include "processors/MagneticSimulator.h"
#include "physical_models/ReluctanceNetwork.h"
#include "physical_models/Inductance.h"
#include "physical_models/Reluctance.h"
#include "processors/Inputs.h"
#include "json.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <algorithm>
#include <sstream>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <magic_enum.hpp>
#include <vector>
using json = nlohmann::json;
#include <typeinfo>

using namespace MAS;
using namespace OpenMagnetics;

namespace { 

auto masPath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("MAS/").string();
std::string filePath = std::source_location::current().file_name();
double maximumError = 0.05;

TEST_CASE("E_55_21", "[constructive-model][core][processed-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);
    Core core(coreJson, true);

    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_E_55_21_N97_additive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000353 * numberStacks, 0.000353 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.124, 0.124 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(4.4e-05 * numberStacks, 4.4e-05 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.00035 * numberStacks, 0.00035 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.037, 0.037 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.01015, 0.01015 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0172, 0.0172 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.021 * numberStacks, 0.021 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.00935, 0.00935 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.021 * numberStacks, 0.021 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.00935, 0.00935 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.021 * numberStacks, 0.021 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("E_55_28_21", "[constructive-model][core][processed-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_28_21_3C95_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_E_55_28_21_3C95_additive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000353 * numberStacks, 0.000353 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.124, 0.124 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(4.4e-05 * numberStacks, 4.4e-05 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.00035 * numberStacks, 0.00035 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.037, 0.037 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.01015, 0.01015 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0172, 0.0172 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.021 * numberStacks, 0.021 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.00935, 0.00935 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.021 * numberStacks, 0.021 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.00935, 0.00935 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.021 * numberStacks, 0.021 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("E_19_8_5", "[constructive-model][core][processed-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_19_8_5_N87_substractive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_E_19_8_5_N87_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000225 * numberStacks, 0.0000225 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0396, 0.0396 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000891 * numberStacks, 0.000000891 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000221 * numberStacks, 0.0000221 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0114, 0.0114 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.00475, 0.00475 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0048, 0.0048 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0048 * numberStacks, 0.0048 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.00235, 0.00235 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0048 * numberStacks, 0.0048 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.00235, 0.00235 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0048 * numberStacks, 0.0048 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("ETD_39_20_13", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_ETD_39_20_13_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "ETD 39/20/13";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_ETD_39_20_13_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000125 * numberStacks, 0.000125 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0922, 0.0922 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000011500 * numberStacks, 0.000011500 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000123 * numberStacks, 0.000123 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0282, 0.0282 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.00825, 0.00825 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0128, 0.0128 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0128 * numberStacks, 0.0128 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.0048, 0.0048 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0128 * numberStacks, 0.0128 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.0048, 0.0048 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0128 * numberStacks, 0.0128 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("ETD_19_14_8", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_ETD_19_14_8_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "ETD 19/14/8";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_ETD_19_14_8_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000441 * numberStacks, 0.0000441 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0553, 0.0553 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000002440 * numberStacks, 0.000002440 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000395 * numberStacks, 0.0000395 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0184, 0.0184 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0034, 0.0034 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0076, 0.0076 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0076 * numberStacks, 0.0076 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.00255, 0.00255 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0076 * numberStacks, 0.0076 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.00255, 0.00255 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0076 * numberStacks, 0.0076 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("ETD_54_28_19", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_ETD_54_28_19_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "ETD 54/28/19";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_ETD_54_28_19_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000280 * numberStacks, 0.000280 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.127, 0.127 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000035600 * numberStacks, 0.000035600 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000280 * numberStacks, 0.000280 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0396, 0.0396 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0104, 0.0104 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0193, 0.0193 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0193 * numberStacks, 0.0193 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.0072, 0.0072 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0193 * numberStacks, 0.0193 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.0072, 0.0072 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0193 * numberStacks, 0.0193 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("ER_54_18_18", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_ER_54_18_18_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "ER 54/18/18";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_ER_54_18_18_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000256 * numberStacks, 0.000256 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.090, 0.090 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000023000 * numberStacks, 0.000023000 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000252 * numberStacks, 0.000252 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0216, 0.0216 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.01025, 0.01025 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0183, 0.0183 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0183 * numberStacks, 0.0183 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.007, 0.007 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0183 * numberStacks, 0.0183 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.007, 0.007 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0183 * numberStacks, 0.0183 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("ER_18_3_10", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_ER_18_3_10_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "ER 18/3/10";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_ER_18_3_10_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000302 * numberStacks, 0.0000302 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0221, 0.0221 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000667 * numberStacks, 0.000000667 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000301 * numberStacks, 0.0000301 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0031, 0.0031 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0047, 0.0047 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0062, 0.0062 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0062 * numberStacks, 0.0062 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_minimum_width().value(), Catch::Matchers::WithinAbs(0.0012, 0.0012 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.01 * numberStacks, 0.01 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_minimum_width().value(), Catch::Matchers::WithinAbs(0.0012, 0.0012 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.01 * numberStacks, 0.01 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("E_102_20_38", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_E_102_20_38_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "ELP 102/20/38";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 2;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_E_102_20_38_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000538 * numberStacks, 0.000538 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.1476, 0.1476 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000079410 * numberStacks, 0.000079410 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0005245 * numberStacks, 0.0005245 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0266, 0.0266 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.036, 0.036 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.014, 0.014 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0375 * numberStacks, 0.0375 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.008, 0.008 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0375 * numberStacks, 0.0375 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.008, 0.008 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0375 * numberStacks, 0.0375 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("E_14_3_5_5", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_E_14_3.5_5_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "ELP 14/3.5/5";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 3;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_E_14_3.5_5_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000143 * numberStacks, 0.0000143 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0207, 0.0207 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000296 * numberStacks, 0.000000296 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000139 * numberStacks, 0.0000139 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.004, 0.004 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.004, 0.004 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.003, 0.003 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.005 * numberStacks, 0.005 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.0015, 0.0015 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.005 * numberStacks, 0.005 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.0015, 0.0015 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.005 * numberStacks, 0.005 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("EL_25_4_3", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_E_25_4.3_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EL 25/4.3";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_E_25_4.3_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000856 * numberStacks, 0.0000856 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.030, 0.030 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000002570 * numberStacks, 0.000002570 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000083 * numberStacks, 0.000083 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.004, 0.004 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.007255, 0.007255 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.00632, 0.00632 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.01454 * numberStacks, 0.01454 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.002085, 0.002085 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.020 * numberStacks, 0.020 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.002085, 0.002085 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.020 * numberStacks, 0.020 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::OBLONG);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("EL_11_2", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_E_11_2_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EL 11/2";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_E_11_2_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000165 * numberStacks, 0.0000165 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0137, 0.0137 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000226 * numberStacks, 0.000000226 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000159 * numberStacks, 0.0000159 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.002, 0.002 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.003195, 0.003195 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.00278, 0.00278 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0064 * numberStacks, 0.0064 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.000915, 0.000915 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0088 * numberStacks, 0.0088 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.000915, 0.000915 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0088 * numberStacks, 0.0088 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::OBLONG);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("EC_70", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_EC_70_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EC 70";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_EC_70_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000280 * numberStacks, 0.000280 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.144, 0.144 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000040420 * numberStacks, 0.000040420 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000211 * numberStacks, 0.000211 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0455, 0.0455 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0141, 0.0141 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0164, 0.0164 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0164 * numberStacks, 0.0164 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.013, 0.013 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0164 * numberStacks, 0.0164 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.013, 0.013 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0164 * numberStacks, 0.0164 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("EFD_10_5_3", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_EFD_10_5_3_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EFD 10/5/3";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_EFD_10_5_3_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000072 * numberStacks, 0.0000072 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0231, 0.0231 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000166 * numberStacks, 0.000000166 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000065 * numberStacks, 0.0000065 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0075, 0.0075 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.00155, 0.00155 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.00455, 0.00455 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.00145 * numberStacks, 0.00145 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.001425, 0.001425 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0027 * numberStacks, 0.0027 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.001425, 0.001425 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0027 * numberStacks, 0.0027 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("EFD_30_15_9", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_EFD_30_15_9_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EFD 30/15/9";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_EFD_30_15_9_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000069 * numberStacks, 0.000069 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.068, 0.068 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000004690 * numberStacks, 0.000004690 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000069 * numberStacks, 0.000069 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0224, 0.0224 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0039, 0.0039 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0146, 0.0146 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0049 * numberStacks, 0.0049 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.0038, 0.0038 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0091 * numberStacks, 0.0091 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.0038, 0.0038 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0091 * numberStacks, 0.0091 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("EQ_30_8_20", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_EQ_30_8_20_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EQ 30/8/20";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_EQ_30_8_20_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000108 * numberStacks, 0.000108 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.046, 0.046 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000004970 * numberStacks, 0.000004970 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000095 * numberStacks, 0.000095 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0106, 0.0106 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0075, 0.0075 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.011, 0.011 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.011 * numberStacks, 0.011 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_minimum_width().value(), Catch::Matchers::WithinAbs(0.002, 0.002 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.020 * numberStacks, 0.020 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_minimum_width().value(), Catch::Matchers::WithinAbs(0.002, 0.002 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.020 * numberStacks, 0.020 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("EPX_10", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_EPX_10_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EPX 10";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_EPX_10_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000159 * numberStacks, 0.0000159 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0217, 0.0217 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000345 * numberStacks, 0.000000345 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000132 * numberStacks, 0.0000132 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0072, 0.0072 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.002825, 0.002825 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 3u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.00345, 0.00345 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.00485 * numberStacks, 0.00485 * numberStacks * 0.2));
    // Lateral depth updated after fixing the integer-division bug that dropped
    // the round bore term from the EP-family lateral leg area (CorePiece.cpp)
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.01027 * numberStacks, 0.01027 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.01027 * numberStacks, 0.01027 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::OBLONG);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("EPX_7", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_EPX_7_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EPX 7";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_EPX_7_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000172 * numberStacks, 0.0000172 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0157, 0.0157 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000270 * numberStacks, 0.000000270 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000139 * numberStacks, 0.0000139 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0045, 0.0045 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0019, 0.0019 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 2u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0034, 0.0034 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0057 * numberStacks, 0.0057 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0014 * numberStacks, 0.0014 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::OBLONG);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("EPO_13", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_EPO_13_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EPO 13";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_EPO_13_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000193 * numberStacks, 0.0000193 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0258, 0.0258 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000498 * numberStacks, 0.000000498 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000149 * numberStacks, 0.0000149 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.009, 0.009 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0026, 0.0026 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 3u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0045, 0.0045 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0045 * numberStacks, 0.0045 * numberStacks * 0.2));
    // Lateral depth updated after fixing the integer-division bug that dropped
    // the round bore term from the EP-family lateral leg area (CorePiece.cpp)
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.01068 * numberStacks, 0.01068 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.01068 * numberStacks, 0.01068 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("LP_42_25_15_8", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_LP_42_25_15_8_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "LP 42/25/15.8";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_LP_42_25_15_8_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000206 * numberStacks, 0.000206 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0901, 0.0901 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000018560 * numberStacks, 0.000018560 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000206 * numberStacks, 0.000206 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0228, 0.0228 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0095, 0.0095 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 3u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0162, 0.0162 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0162 * numberStacks, 0.0162 * numberStacks * 0.2));
    // Lateral depth updated after fixing the integer-division bug that dropped
    // the round bore term from the EP-family lateral leg area (CorePiece.cpp)
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0359 * numberStacks, 0.0359 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.0359 * numberStacks, 0.0359 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("EP_7", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_EP_7_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EP 7";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_EP_7_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000103 * numberStacks, 0.0000103 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0157, 0.0157 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000162 * numberStacks, 0.000000162 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000085 * numberStacks, 0.0000085 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.005, 0.005 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0019, 0.0019 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 2u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0034, 0.0034 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0034 * numberStacks, 0.0034 * numberStacks * 0.2));
    // Lateral width updated after fixing the integer-division bug that dropped
    // the round bore term from the EP-family lateral leg area (CorePiece.cpp)
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.0256, 0.0256 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.00095 * numberStacks, 0.00095 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("EP_20", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_EP_20_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "EP 20";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_EP_20_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000078 * numberStacks, 0.000078 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.040, 0.040 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000003120 * numberStacks, 0.000003120 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000060 * numberStacks, 0.000060 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.014, 0.014 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.00355, 0.00355 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 2u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.009, 0.009 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.009 * numberStacks, 0.009 * numberStacks * 0.2));
    // Lateral width updated after fixing the integer-division bug that dropped
    // the round bore term from the EP-family lateral leg area (CorePiece.cpp)
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.0807, 0.0807 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.00275 * numberStacks, 0.00275 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("RM_14", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_RM_14_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "RM 14";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_RM_14_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000200 * numberStacks, 0.000200 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.070, 0.070 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000014000 * numberStacks, 0.000014000 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000170 * numberStacks, 0.000170 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0208, 0.0208 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.007, 0.007 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.015, 0.015 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.015 * numberStacks, 0.015 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.0066 * numberStacks, 0.0066 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.0066 * numberStacks, 0.0066 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("RM_7LP", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_RM_7LP_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "RM 7LP";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_RM_7LP_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    // ABT #783: these four were harvested in 2022, when "RM 7LP" was only an ALIAS pointing at
    // RM 7/10 — the WITH-centre-hole part. They were therefore RM 7's figures (Ae 40 mm2,
    // Ve 1190 mm3, Amin 32.3 mm2), and Amin went red the moment MAS 92a2af8 dropped the wrong LP
    // aliases and gave RM 7LP its own record. TDK rm_7.pdf, ordering code B65819P, header
    // "Without center hole", publishes for the LP set:
    //     le = 23.5 mm, Ae = 45.3 mm2, Amin = 39.6 mm2, Ve = 1060 mm3
    // MKF computes le 24.40 (+3.8 %), Ae 43.70 (-3.5 %), Amin 39.592 (-0.02 %), Ve 1066 (+0.6 %).
    // H is absent from the record BY DESIGN (no centre hole), so d4 = 0 is correct, not a
    // fallback; the subtype-2 branch of CorePieceRm never reads C, so its absence is inert.
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000453 * numberStacks, 0.0000453 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0235, 0.0235 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000001060 * numberStacks, 0.000001060 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000396 * numberStacks, 0.0000396 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0047, 0.0047 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.00375, 0.00375 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.00725, 0.00725 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.00725 * numberStacks, 0.00725 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.002775 * numberStacks, 0.002775 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.002775 * numberStacks, 0.002775 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("PQ_20_16", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_PQ_20_16_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "PQ 20/16";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_PQ_20_16_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000632 * numberStacks, 0.0000632 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0372, 0.0372 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000002360 * numberStacks, 0.000002360 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000544 * numberStacks, 0.0000544 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.01030, 0.01030 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0046, 0.0046 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0088, 0.0088 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0088 * numberStacks, 0.0088 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.014 * numberStacks, 0.014 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.014 * numberStacks, 0.014 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("PQ_107_87", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_PQ_107_87_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "PQ 107/87";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_PQ_107_87_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.001428 * numberStacks, 0.001428 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.204, 0.204 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000290600 * numberStacks, 0.000290600 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.001320 * numberStacks, 0.001320 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.056, 0.056 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.02635, 0.02635 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.041, 0.041 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.041 * numberStacks, 0.041 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.070 * numberStacks, 0.070 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_depth(), Catch::Matchers::WithinAbs(0.070 * numberStacks, 0.070 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("PM_114_93", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_PM_114_93_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "PM 114/93";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_PM_114_93_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.001720 * numberStacks, 0.001720 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.200, 0.200 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000344000 * numberStacks, 0.000344000 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.001380 * numberStacks, 0.001380 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.063, 0.063 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0225, 0.0225 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.043, 0.043 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.043 * numberStacks, 0.043 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.013 * numberStacks, 0.013 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.013 * numberStacks, 0.013 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("P_150_30", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_P_150_30_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "P 150/30";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_P_150_30_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.003580 * numberStacks, 0.003580 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.160, 0.160 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.00056600 * numberStacks, 0.00056600 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.002800 * numberStacks, 0.002800 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.030, 0.030 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0325, 0.0325 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.065, 0.065 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.065 * numberStacks, 0.065 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.010 * numberStacks, 0.010 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.010 * numberStacks, 0.00515 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("P_11_7", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_P_11_7_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "P 11/7";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_P_11_7_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0000162 * numberStacks, 0.0000162 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.0155, 0.0155 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000251 * numberStacks, 0.000000251 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.0000132 * numberStacks, 0.0000132 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.00440, 0.00440 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.00215, 0.00215 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0047, 0.0047 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0047 * numberStacks, 0.0047 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.00105 * numberStacks, 0.00105 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.00105 * numberStacks, 0.00105 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("P_7_4", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_P_7_4_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "P 7/4";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_P_7_4_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000007 * numberStacks, 0.000007 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.010, 0.010 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000070 * numberStacks, 0.000000070 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000006 * numberStacks, 0.000006 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0028, 0.0028 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0014, 0.0014 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.003, 0.003 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.003 * numberStacks, 0.003 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.00075 * numberStacks, 0.00075 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[2].get_width(), Catch::Matchers::WithinAbs(0.00075 * numberStacks, 0.00075 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::IRREGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[2].get_shape() == ColumnShape::IRREGULAR);
}

TEST_CASE("U_79_129_31", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_U_79_129_31_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "U 79/129/31";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_U_79_129_31_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000693 * numberStacks, 0.000693 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.309, 0.309 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000214220 * numberStacks, 0.000214220 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000693 * numberStacks, 0.000693 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.085, 0.085 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.034, 0.034 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.022, 0.022 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0315 * numberStacks, 0.0315 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.022 * numberStacks, 0.022 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0315 * numberStacks, 0.0315 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("U_26_22_16", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_U_26_22_16_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "U 26/22/16";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_U_26_22_16_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000131 * numberStacks, 0.000131 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.098, 0.098 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000012800 * numberStacks, 0.000012800 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000129 * numberStacks, 0.000129 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.026, 0.026 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.009, 0.009 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0084, 0.0084 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.016 * numberStacks, 0.016 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.0084 * numberStacks, 0.0084 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.016 * numberStacks, 0.016 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("UR_48_39_17", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_UR_48_39_17_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "UR 48/39/17";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_UR_48_39_17_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000215 * numberStacks, 0.000215 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.186, 0.186 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000039990 * numberStacks, 0.000039990 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000215 * numberStacks, 0.000215 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0538, 0.0538 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0174, 0.0174 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 2u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.017, 0.017 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.017 * numberStacks, 0.017 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.013 * numberStacks, 0.013 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.017 * numberStacks, 0.017 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("UR_70_33_17", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_UR_70_33_17_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "UR 70/33/17";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_UR_70_33_17_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000214 * numberStacks, 0.000214 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.197, 0.197 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000043800 * numberStacks, 0.000043800 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000214 * numberStacks, 0.000214 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.0381, 0.0381 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.035, 0.035 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 2u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.01725, 0.01725 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.01725 * numberStacks, 0.01725 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.01725 * numberStacks, 0.01725 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.01725 * numberStacks, 0.01725 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::ROUND);
}

TEST_CASE("UR_55_39_36", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_UR_55_39_36_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "UR 55/38/36";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_UR_55_39_36_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000418 * numberStacks, 0.000418 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.188, 0.188 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000078570 * numberStacks, 0.000078570 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000418 * numberStacks, 0.000418 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.051, 0.051 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0196, 0.0196 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 2u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0235, 0.0235 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0235 * numberStacks, 0.0235 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.012 * numberStacks, 0.012 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.036 * numberStacks, 0.036 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("UR_64_40_20", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_UR_64_40_20_N97_substractive";
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "UR 64/40/20";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_UR_64_40_20_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000290 * numberStacks, 0.000290 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.210, 0.210 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000061000 * numberStacks, 0.000061000 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000290 * numberStacks, 0.000290 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.053, 0.053 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0232, 0.0232 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 2u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.020, 0.020 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.020 * numberStacks, 0.020 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.020 * numberStacks, 0.020 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.020 * numberStacks, 0.020 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::ROUND);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() == ColumnShape::ROUND);
}

TEST_CASE("UT_20", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_UT_20_N97";
    coreJson["functionalDescription"]["type"] = "pieceAndPlate";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "UT 20";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    auto geometrical_description = *(core.get_geometrical_description());

    REQUIRE(*(core.get_name()) == "core_UT_20_N97");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE(geometrical_description[0].get_type() == CoreGeometricalDescriptionElementType::HALF_SET);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000013 * numberStacks, 0.000013 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.053, 0.053 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000000688 * numberStacks, 0.000000688 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000013 * numberStacks, 0.000013 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_height()), Catch::Matchers::WithinAbs(0.016, 0.016 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_width()), Catch::Matchers::WithinAbs(0.0075, 0.0075 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.0041, 0.0041 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.0046 * numberStacks, 0.0046 * numberStacks * 0.2));
    // Return leg A - E - F = 14.1 - 7.5 - 4.1 = 2.5 mm (it read the symmetric (A - E)/2 = 3.3 mm
    // before the UT columns took F into account).
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_width(), Catch::Matchers::WithinAbs(0.0025 * numberStacks, 0.0025 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[1].get_depth(), Catch::Matchers::WithinAbs(0.0046 * numberStacks, 0.0046 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() ==
          ColumnShape::RECTANGULAR);
    REQUIRE(core.get_processed_description()->get_columns()[1].get_shape() ==
          ColumnShape::RECTANGULAR);
}

TEST_CASE("UT_20_Columns_Are_The_Wound_Leg_F_And_The_Return_Leg", "[constructive-model][core][processed-description][ut-columns]") {
    // MAS 'UT 20': A 14.1, C 4.6, D 16, E 7.5, F 4.1 mm. The wound leg is F wide and the return
    // leg takes the rest of the width, A - E - F = 2.5 mm; get_shape_constants (Ae/le) has always
    // used that split, while the columns, the winding window and the column positions assumed two
    // equal (A - E)/2 = 3.3 mm legs.
    settings.reset();
    auto coreShape = OpenMagnetics::find_core_shape_by_name("UT 20");
    Core core(coreShape, OpenMagnetics::find_core_material_by_name("3C95"));
    core.process_data();
    auto processedDescription = core.get_processed_description().value();
    auto columns = processedDescription.get_columns();
    REQUIRE(columns.size() == 2);
    double halfDigit = 0.05e-3;  // MAS states these dimensions to 0.1 mm
    CHECK_THAT(columns[0].get_width(), Catch::Matchers::WithinAbs(4.1e-3, halfDigit));
    CHECK_THAT(columns[1].get_width(), Catch::Matchers::WithinAbs(2.5e-3, halfDigit));
    CHECK_THAT(columns[0].get_area(), Catch::Matchers::WithinAbs(4.1e-3 * 4.6e-3, 1e-9));
    CHECK_THAT(columns[1].get_area(), Catch::Matchers::WithinAbs(2.5e-3 * 4.6e-3, 1e-9));
    // Column frame: origin on the wound leg's axis. Return-leg axis at F/2 + E + (A-E-F)/2 = 10.8 mm;
    // window centre at the wound leg's face plus half the window, F/2 + E/2 = 5.8 mm.
    CHECK_THAT(columns[1].get_coordinates()[0], Catch::Matchers::WithinAbs(10.8e-3, halfDigit));
    auto windingWindow = processedDescription.get_winding_windows()[0];
    CHECK_THAT(windingWindow.get_width().value(), Catch::Matchers::WithinAbs(7.5e-3, halfDigit));
    CHECK_THAT(windingWindow.get_coordinates().value()[0], Catch::Matchers::WithinAbs(5.8e-3, halfDigit));
    // The window's inner edge is the wound leg's face and its outer edge the return leg's face.
    CHECK_THAT(windingWindow.get_coordinates().value()[0] - windingWindow.get_width().value() / 2,
               Catch::Matchers::WithinAbs(columns[0].get_width() / 2, 1e-9));
    CHECK_THAT(windingWindow.get_coordinates().value()[0] + windingWindow.get_width().value() / 2,
               Catch::Matchers::WithinAbs(columns[1].get_coordinates()[0] - columns[1].get_width() / 2, 1e-9));
    auto effective = processedDescription.get_effective_parameters();
    // Ae/le come from get_shape_constants (IEC 63182 form), which already split the legs F / A-E-F,
    // so the column fix leaves them where they were: 12.26 mm^2 / 53.20 mm, pinned to the printed
    // digit. TDK publishes 12.1 mm^2 / 52.9 mm for its FT20.6 (UT 20) set, 1.3 % / 0.6 % below.
    CHECK_THAT(effective.get_effective_area() * 1e6, Catch::Matchers::WithinAbs(12.26, 0.005));
    CHECK_THAT(effective.get_effective_length() * 1e3, Catch::Matchers::WithinAbs(53.20, 0.005));
}

TEST_CASE("T_40_24_16", "[constructive-model][core][processed-description]") {
    json coreJson;
    coreJson["functionalDescription"] = json();
    coreJson["name"] = "core_T_40_24_16_N97_substractive";
    coreJson["functionalDescription"]["type"] = "toroidal";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "T 40/24/16";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core core(coreJson, true);
    double numberStacks = coreJson["functionalDescription"]["numberStacks"];

    REQUIRE(*(core.get_name()) == "core_T_40_24_16_N97_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.000125 * numberStacks, 0.000125 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_length(), Catch::Matchers::WithinAbs(0.09629, 0.09629 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_volume(), Catch::Matchers::WithinAbs(0.000012070 * numberStacks, 0.000012070 * numberStacks * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_minimum_area(), Catch::Matchers::WithinAbs(0.000125 * numberStacks, 0.000125 * numberStacks * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_radial_height()), Catch::Matchers::WithinAbs(0.012, 0.012 * 0.2));
    REQUIRE_THAT(*(core.get_processed_description()->get_winding_windows()[0].get_angle()), Catch::Matchers::WithinAbs(360, 360 * 0.2));
    REQUIRE(core.get_processed_description()->get_columns().size() == 1u);
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_width(), Catch::Matchers::WithinAbs(0.008, 0.008 * 0.2));
    REQUIRE_THAT(core.get_processed_description()->get_columns()[0].get_depth(), Catch::Matchers::WithinAbs(0.016 * numberStacks, 0.020 * numberStacks * 0.2));
    REQUIRE(core.get_processed_description()->get_columns()[0].get_shape() == ColumnShape::RECTANGULAR);
}

TEST_CASE("Core_Processed_Description_Web_0", "[constructive-model][core][processed-description][bug]") {
    auto coreJson = json::parse(
        "{\"name\": \"default\", \"functionalDescription\": {\"gapping\": [{\"area\": 0.000123, \"coordinates\": "
        "[0.0, 0.0, 0.0], \"distanceClosestNormalSurface\": 0.01455, \"length\": 0.0001, \"sectionDimensions\": "
        "[0.0125, 0.0125], \"shape\": \"round\", \"type\": \"subtractive\"}, {\"area\": 6.2e-05, \"coordinates\": "
        "[0.017301, 0.0005, 0.0], \"distanceClosestNormalSurface\": 0.014598, \"length\": 5e-06, "
        "\"sectionDimensions\": [0.004501, 0.0125], \"shape\": \"irregular\", \"type\": \"residual\"}, {\"area\": "
        "6.2e-05, \"coordinates\": [-0.017301, 0.0, 0.0], \"distanceClosestNormalSurface\": 0.014598, \"length\": "
        "5e-06, \"sectionDimensions\": [0.004501, 0.0125], \"shape\": \"irregular\", \"type\": \"residual\"}], "
        "\"material\": \"3C97\", \"numberStacks\": 1, \"shape\": {\"aliases\": [], \"dimensions\": {\"A\": 0.0125, "
        "\"B\": 0.0064, \"C\": 0.0088, \"D\": 0.0046, \"E\": 0.01, \"F\": 0.0043, \"G\": 0.0, \"H\": 0.0, \"K\": "
        "0.0023}, \"family\": \"ep\", \"familySubtype\": \"1\", \"name\": \"Custom\", \"type\": \"custom\"}, "
        "\"type\": \"two-piece set\"}, \"geometricalDescription\": null, \"processedDescription\": null}");

    Core core(coreJson, true);

    REQUIRE(core.get_processed_description()->get_columns().size() == 2u);
}

TEST_CASE("Core_Processed_Description_Web_1", "[constructive-model][core][processed-description][bug]") {
    auto coreJson = json::parse(
        "{\"name\": \"default\", \"functionalDescription\": {\"gapping\": [], \"material\": \"3C97\", "
        "\"numberStacks\": 1, \"shape\": {\"aliases\": [], \"dimensions\": {\"A\": 0.0308, \"B\": 0.0264, \"C\": "
        "0.0265, \"D\": 0.016, \"E\": 0.01, \"G\": 0.0, \"H\": 0.0}, \"family\": \"u\", \"familySubtype\": \"1\", "
        "\"name\": \"Custom\", \"type\": \"custom\"}, \"type\": \"two-piece set\"}}");

    Core core(coreJson, true);

    REQUIRE_THAT(core.get_processed_description()->get_effective_parameters().get_effective_area(), Catch::Matchers::WithinAbs(0.0002756, 0.0002756 * 0.2));
    auto functionalDescription = core.get_functional_description();
}

TEST_CASE("Test_Core_All_Shapes", "[constructive-model][core][processed-description]") {
    settings.set_use_toroidal_cores(true);
    auto shapeNames = get_core_shape_names();
    for (auto shapeName : shapeNames) {
        if (shapeName.contains("PQI") || shapeName.contains("UI ")) {
            continue;
        }
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, json::parse("[]"), 1, "Dummy");
        // if ((core.get_processed_description()->get_effective_parameters().get_effective_area() <= 0) ||
        //     (core.get_processed_description()->get_effective_parameters().get_effective_length() <= 0) ||
        //     (core.get_processed_description()->get_effective_parameters().get_effective_volume() <= 0) ||
        //     (core.get_processed_description()->get_effective_parameters().get_minimum_area() <= 0)) {

        //     std::cout << "shapeName: " << shapeName << std::endl;
        // }

        REQUIRE(core.get_processed_description()->get_effective_parameters().get_effective_area() > 0);
        REQUIRE(core.get_processed_description()->get_effective_parameters().get_effective_length() > 0);
        REQUIRE(core.get_processed_description()->get_effective_parameters().get_effective_volume() > 0);
        REQUIRE(core.get_processed_description()->get_effective_parameters().get_minimum_area() > 0);
    }
}

TEST_CASE("Core_Processed_Description_Web_2", "[constructive-model][core][processed-description][bug][smoke-test]") {
    auto coreJson = json::parse(R"({"functionalDescription": {"type": "twoPieceSet", "name": "150-2646", "shape": {"aliases": ["ER 9.5/5", "ER 9.5"], "dimensions": {"A": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00955, "minimum": 0.00915, "nominal": null}, "B": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00253, "minimum": 0.00238, "nominal": null}, "C": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.005, "minimum": 0.0048, "nominal": null}, "D": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00175, "minimum": 0.0016, "nominal": null}, "E": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00775, "minimum": 0.0075, "nominal": null}, "F": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.00355, "minimum": 0.00325, "nominal": null}, "G": {"excludeMaximum": null, "excludeMinimum": null, "maximum": 0.0074, "minimum": 0.007, "nominal": null}}, "family": "planarER", "familySubtype": null, "magneticCircuit": "open", "name": "ER 9.5/2.5/5", "type": "standard"}, "material": {"alternatives": null, "application": null, "bhCycle": null, "coerciveForce": [{"magneticField": 27.2, "magneticFluxDensity": 0.0, "temperature": 100.0}, {"magneticField": 36.5, "magneticFluxDensity": 0.0, "temperature": 25.0}], "commercialName": null, "curieTemperature": 240.0, "density": 4700.0, "family": "TP", "heatCapacity": null, "heatConductivity": null, "manufacturerInfo": {"cost": null, "datasheetUrl": null, "description": null, "family": null, "name": "TDG", "orderCode": null, "reference": null, "status": null}, "massLosses": null, "material": "ferrite", "materialComposition": "MnZn", "name": "TP5", "permeability": {"amplitude": null, "complex": null, "initial": [{"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": -38.0172, "tolerance": null, "value": 964.291}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": -32.5809, "tolerance": null, "value": 976.475}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": -27.3041, "tolerance": null, "value": 989.988}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": -22.0269, "tolerance": null, "value": 1007.57}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": -16.7495, "tolerance": null, "value": 1026.22}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": -11.6628, "tolerance": null, "value": 1053.38}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": -6.19159, "tolerance": null, "value": 1087.54}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": -0.741648, "tolerance": null, "value": 1116.03}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 4.36765, "tolerance": null, "value": 1158.76}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 9.64787, "tolerance": null, "value": 1198.91}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 14.9285, "tolerance": null, "value": 1242.43}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 20.2095, "tolerance": null, "value": 1288.29}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 25.4907, "tolerance": null, "value": 1335.71}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 30.772100000000002, "tolerance": null, "value": 1384.68}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 36.3101, "tolerance": null, "value": 1440.25}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 42.6696, "tolerance": null, "value": 1503.07}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 47.6867, "tolerance": null, "value": 1537.3}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 52.8575, "tolerance": null, "value": 1586.52}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 58.1382, "tolerance": null, "value": 1630.56}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 63.4186, "tolerance": null, "value": 1671.75}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 68.6985, "tolerance": null, "value": 1709.57}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 73.9781, "tolerance": null, "value": 1744.79}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 79.3364, "tolerance": null, "value": 1771.53}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 84.5358, "tolerance": null, "value": 1804.85}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 89.8141, "tolerance": null, "value": 1830.21}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 95.0919, "tolerance": null, "value": 1852.2}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 100.369, "tolerance": null, "value": 1864.85}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 105.644, "tolerance": null, "value": 1866.34}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 110.918, "tolerance": null, "value": 1865.76}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 116.193, "tolerance": null, "value": 1862.84}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 121.387, "tolerance": null, "value": 1858.06}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 126.742, "tolerance": null, "value": 1855.7}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 132.016, "tolerance": null, "value": 1850.71}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 137.291, "tolerance": null, "value": 1848.05}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 142.565, "tolerance": null, "value": 1844.09}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 147.84, "tolerance": null, "value": 1842.99}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 153.115, "tolerance": null, "value": 1842.93}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 158.55, "tolerance": null, "value": 1843.81}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 163.665, "tolerance": null, "value": 1849.28}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 168.941, "tolerance": null, "value": 1855.18}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 174.217, "tolerance": null, "value": 1861.35}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 179.493, "tolerance": null, "value": 1868.03}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 184.769, "tolerance": null, "value": 1875.23}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 190.044, "tolerance": null, "value": 1880.61}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 195.319, "tolerance": null, "value": 1880.29}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 200.593, "tolerance": null, "value": 1874.25}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 207.786, "tolerance": null, "value": 1871.05}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 213.062, "tolerance": null, "value": 1879.29}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 218.338, "tolerance": null, "value": 1889.6}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 223.614, "tolerance": null, "value": 1898.88}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 228.89, "tolerance": null, "value": 1906.34}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 234.166, "tolerance": null, "value": 1914.06}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 239.521, "tolerance": null, "value": 1917.97}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 244.719, "tolerance": null, "value": 1933.65}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 249.996, "tolerance": null, "value": 1952.0}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 255.274, "tolerance": null, "value": 1978.06}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 260.707, "tolerance": null, "value": 1965.15}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 263.777, "tolerance": null, "value": 1911.43}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 265.92, "tolerance": null, "value": 1491.87}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 264.844, "tolerance": null, "value": 1819.13}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 266.953, "tolerance": null, "value": 994.433}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 265.723, "tolerance": null, "value": 1733.09}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 265.973, "tolerance": null, "value": 1652.04}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 266.251, "tolerance": null, "value": 1577.83}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 266.707, "tolerance": null, "value": 1402.02}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 266.539, "tolerance": null, "value": 1337.81}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 267.166, "tolerance": null, "value": 1247.08}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 266.996, "tolerance": null, "value": 1170.84}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 267.338, "tolerance": null, "value": 1094.92}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 268.075, "tolerance": null, "value": 867.595}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 267.904, "tolerance": null, "value": 781.74}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 268.452, "tolerance": null, "value": 698.017}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 268.363, "tolerance": null, "value": 624.291}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 268.993, "tolerance": null, "value": 554.361}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 269.313, "tolerance": null, "value": 383.526}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 269.278, "tolerance": null, "value": 295.597}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 269.158, "tolerance": null, "value": 471.599}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 269.798, "tolerance": null, "value": 193.482}, {"frequency": null, "magneticFieldDcBias": null, "magneticFluxDensityPeak": null, "modifiers": null, "temperature": 269.896, "tolerance": null, "value": 130.059}]}, "remanence": [{"magneticField": 0.0, "magneticFluxDensity": 0.098, "temperature": 100.0}, {"magneticField": 0.0, "magneticFluxDensity": 0.14, "temperature": 25.0}], "resistivity": [{"temperature": 20.0, "value": 8.0}], "saturation": [{"magneticField": 1194.0, "magneticFluxDensity": 0.38, "temperature": 100.0}, {"magneticField": 1194.0, "magneticFluxDensity": 0.47000000000000003, "temperature": 25.0}], "type": "commercial", "volumetricLosses": {"default": [{"a": null, "b": null, "c": null, "coefficients": null, "d": null, "factors": null, "method": "steinmetz", "ranges": [{"alpha": 1.5832445907356367, "beta": 3.447276210669818, "ct0": 0.0006981954642389527, "ct1": -0.02648487944707231, "ct2": -0.0001649186139824856, "k": 2.0736187833042155, "maximumFrequency": 150000.0, "minimumFrequency": 1.0}, {"alpha": 2.0382319724990148, "beta": 3.044361726422575, "ct0": 10.063670862549936, "ct1": 7.787255730814788, "ct2": -101.06805047707402, "k": 0.002087675611586363, "maximumFrequency": 1000000.0, "minimumFrequency": 150000.0}, {"alpha": 1.443736158982313, "beta": 2.492266808268583, "ct0": 0.0006461213260757808, "ct1": -0.024170654037881944, "ct2": -0.00014177115251103593, "k": 1.7406282450344872, "maximumFrequency": 1000000000.0, "minimumFrequency": 1000000.0}], "referenceVolumetricLosses": null}]}}, "numberStacks": 1, "gapping": []}})");

    Core ungappedCore(coreJson, true);

    OpenMagnetics::Coil coil;
    OpenMagnetics::Winding winding;
    winding.set_number_turns(1);
    coil.get_mutable_functional_description().push_back(winding);

    OpenMagnetics::MagnetizingInductance magnetizingInductanceModel("ZHANG");  // hardcoded
    ungappedCore.process_data();
    OpenMagnetics::Inputs inputs;
    MAS::DesignRequirements designRequirements;
    DimensionWithTolerance inductanceWithTolerance;
    inductanceWithTolerance.set_nominal(OpenMagnetics::roundFloat(4.5000000000000003e-07, 10));
    designRequirements.set_magnetizing_inductance(inductanceWithTolerance);
    inputs.set_design_requirements(designRequirements);

    auto gapping =  magnetizingInductanceModel.calculate_gapping_from_number_turns_and_inductance(ungappedCore, coil, &inputs, OpenMagnetics::GappingType::GROUND);
    // Repro point: a ground gap must be computable for the requested inductance.
    REQUIRE(gapping.size() > 0);
    for (auto& gap : gapping) {
        CHECK(gap.get_length() > 0);
    }
    ungappedCore.get_mutable_functional_description().set_gapping(gapping);
    ungappedCore.process_gap();
    auto functionalDescription = ungappedCore.get_functional_description();
    REQUIRE(functionalDescription.get_gapping().size() == gapping.size());
}

TEST_CASE("E_19_8_5_Geometrical_Description", "[constructive-model][core][geometrical-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_19_8_5_N87_substractive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);
    Core core(coreJson, true);

    auto geometrical_description = *(core.get_geometrical_description());

    REQUIRE(*(core.get_name()) == "core_E_19_8_5_N87_substractive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE(geometrical_description.size() == 2u);
    REQUIRE(geometrical_description[0].get_machining());
    REQUIRE(!geometrical_description[1].get_machining());
    REQUIRE(geometrical_description[0].get_type() == CoreGeometricalDescriptionElementType::HALF_SET);
    REQUIRE(geometrical_description[1].get_type() == CoreGeometricalDescriptionElementType::HALF_SET);
}

TEST_CASE("E_55_21_GeometricalDescription", "[constructive-model][core][geometrical-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);
    Core core(coreJson, true);

    auto geometrical_description = *(core.get_geometrical_description());

    REQUIRE(*(core.get_name()) == "core_E_55_21_N97_additive");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    // ABT #1170: 4 half-set pieces (2 stacks) + one spacer per COLUMN. It used to be 6,
    // with a spacer only under the two lateral legs, while create_spacer_gapping had put an
    // ADDITIVE gap under the centre leg too — that gap had no solid to draw.
    REQUIRE(geometrical_description.size() == 7u);
    for (auto& element : geometrical_description) {
        REQUIRE(!element.get_machining());
    }
    REQUIRE(geometrical_description[4].get_type() == CoreGeometricalDescriptionElementType::SPACER);
    REQUIRE(geometrical_description[5].get_type() == CoreGeometricalDescriptionElementType::SPACER);
    REQUIRE(geometrical_description[6].get_type() == CoreGeometricalDescriptionElementType::SPACER);
}

TEST_CASE("T_40_24_16_2", "[constructive-model][core][geometrical-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_T_40_24_16_N97.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);
    Core core(coreJson, true);

    auto geometrical_description = *(core.get_geometrical_description());

    REQUIRE(*(core.get_name()) == "core_T_40_24_16_N97");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE(geometrical_description.size() == 1u);
}

TEST_CASE("Core_Web_0", "[constructive-model][core][geometrical-description]") {
    auto coreJson = json::parse(R"(
        {"name": "Custom_0", "functionalDescription": {"gapping": [{"area": 0.000114, "coordinates":
        [0.0, -0.00425, 0.0], "distanceClosestNormalSurface": 0.004201, "length": 0.0001,
        "sectionDimensions": [0.012, 0.012], "shape": "round", "type": "subtractive"}, {"area":
        0.000114, "coordinates": [0.0, 0.0, 0.0], "distanceClosestNormalSurface": 0.008451, "length":
        0.0001, "sectionDimensions": [0.012, 0.012], "shape": "round", "type": "subtractive"},
        {"area": 0.000114, "coordinates": [0.0, 0.00425, 0.0], "distanceClosestNormalSurface": 0.004201,
        "length": 0.0001, "sectionDimensions": [0.012, 0.012], "shape": "round", "type":
        "subtractive"}, {"area": 0.000205, "coordinates": [0.017925, 0.0, 0.0],
        "distanceClosestNormalSurface": 0.0085, "length": 5e-06, "sectionDimensions": [0.01025, 0.02],
        "shape": "irregular", "type": "residual"}, {"area": 0.000205, "coordinates": [-0.017925, 0.0,
        0.0], "distanceClosestNormalSurface": 0.0085, "length": 5e-06, "sectionDimensions": [0.01025,
        0.02], "shape": "irregular", "type": "residual"}], "material": "3C97", "numberStacks": 1,
        "shape": {"aliases": [], "dimensions": {"A": 0.03, "B": 0.011800000000000001, "C": 0.02,
        "D": 0.0085, "E": 0.0256, "F": 0.012, "G": 0.017, "H": 0.0}, "family": "lp",
        "familySubtype": "1", "name": "custom", "type": "custom"}, "type": "twoPieceSet"}})");

    Core core(coreJson, true);

    auto geometrical_description = *(core.get_geometrical_description());

    REQUIRE(*(core.get_name()) == "Custom_0");
    REQUIRE(std::get<CoreMaterial>(core.get_mutable_functional_description().get_mutable_material())
              .get_mutable_volumetric_losses()["default"]
              .size() > 0);
    REQUIRE(geometrical_description.size() == 2u);
    REQUIRE(geometrical_description[0].get_machining());
    REQUIRE(geometrical_description[1].get_machining());
    REQUIRE(geometrical_description[0].get_machining()->size() == 2);
    REQUIRE(geometrical_description[1].get_machining()->size() == 2);
    REQUIRE(geometrical_description[0].get_type() == CoreGeometricalDescriptionElementType::HALF_SET);
    REQUIRE(geometrical_description[1].get_type() == CoreGeometricalDescriptionElementType::HALF_SET);
}

TEST_CASE("Test_Core_Geometrical_Description_Web_1", "[constructive-model][core][geometrical-description]") {
    auto coreJson = json::parse(
        "{\"name\": \"default\", \"functionalDescription\": {\"gapping\": [{\"area\": 0.000135, \"coordinates\": "
        "[0.0, 0.0078, 0.0], \"distanceClosestNormalSurface\": 0.00515, \"length\": 0.0001, \"sectionDimensions\": "
        "[0.008401, 0.016], \"shape\": \"rectangular\", \"type\": \"subtractive\"}, {\"area\": 0.000135, "
        "\"coordinates\": [0.0, 0.0026, 0.0], \"distanceClosestNormalSurface\": 0.0047, \"length\": 0.001, "
        "\"sectionDimensions\": [0.008401, 0.016], \"shape\": \"rectangular\", \"type\": \"subtractive\"}, "
        "{\"area\": 0.000135, \"coordinates\": [0.0, -0.0020299999999999997, 0.0], "
        "\"distanceClosestNormalSurface\": 0.00512, \"length\": 0.00016, \"sectionDimensions\": [0.008401, 0.016], "
        "\"shape\": \"rectangular\", \"type\": \"subtractive\"}, {\"area\": 0.000135, \"coordinates\": [0.0, "
        "-0.007549999999999999, 0.0], \"distanceClosestNormalSurface\": 0.0027, \"length\": 0.005, "
        "\"sectionDimensions\": [0.008401, 0.016], \"shape\": \"rectangular\", \"type\": \"subtractive\"}, "
        "{\"area\": 0.000135, \"coordinates\": [0.0174, 0.005, 0.0], \"distanceClosestNormalSurface\": 0.008, "
        "\"length\": 0.003, \"sectionDimensions\": [0.008401, 0.016], \"shape\": \"rectangular\", \"type\": "
        "\"subtractive\"}], \"material\": \"3C97\", \"numberStacks\": 1, \"shape\": {\"aliases\": [], "
        "\"dimensions\": {\"A\": 0.0258, \"B\": 0.0222, \"C\": 0.016, \"D\": 0.013, \"E\": 0.009, \"F\": 0.0125, "
        "\"G\": 0.0, \"H\": 0.0}, \"family\": \"u\", \"familySubtype\": \"1\", \"name\": \"Custom\", \"type\": "
        "\"custom\"}, \"type\": \"two-piece set\"}, \"geometricalDescription\": null, \"processedDescription\": "
        "null}");

    Core core(coreJson, true);

    auto geometrical_description = *(core.get_geometrical_description());

    REQUIRE(geometrical_description.size() == 2u);
    REQUIRE(geometrical_description[0].get_machining());
    REQUIRE(geometrical_description[1].get_machining());
    REQUIRE(geometrical_description[0].get_machining()->size() == 3);
    REQUIRE(geometrical_description[1].get_machining()->size() == 2);
    REQUIRE(geometrical_description[0].get_type() == CoreGeometricalDescriptionElementType::HALF_SET);
    REQUIRE(geometrical_description[1].get_type() == CoreGeometricalDescriptionElementType::HALF_SET);
}

TEST_CASE("E_55_21_all_gaps_residual", "[constructive-model][core][functional-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);
    coreJson["functionalDescription"]["gapping"][0] = coreJson["functionalDescription"]["gapping"][1];

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();

    REQUIRE(functionalDescription.get_gapping().size() == 3u);
    REQUIRE(functionalDescription.get_gapping()[0].get_type() == functionalDescription.get_gapping()[1].get_type());
    REQUIRE(*(functionalDescription.get_gapping()[0].get_shape()) ==
          *(functionalDescription.get_gapping()[1].get_shape()));
    REQUIRE(*(functionalDescription.get_gapping()[0].get_distance_closest_normal_surface()) ==
          *(functionalDescription.get_gapping()[1].get_distance_closest_normal_surface()));
    REQUIRE(functionalDescription.get_gapping()[0].get_length() == functionalDescription.get_gapping()[1].get_length());
    REQUIRE_THAT(*(functionalDescription.get_gapping()[0].get_area()), Catch::Matchers::WithinAbs(*(functionalDescription.get_gapping()[1].get_area()) * 2, 0.2));
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[0] == 0);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[1] == 0);
    REQUIRE((*functionalDescription.get_gapping()[1].get_coordinates())[0] ==
          -(*functionalDescription.get_gapping()[2].get_coordinates())[0]);
}

TEST_CASE("E_55_21_central_gap", "[constructive-model][core][functional-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();

    REQUIRE(functionalDescription.get_gapping().size() == 3u);
    REQUIRE(functionalDescription.get_gapping()[0].get_type() != functionalDescription.get_gapping()[1].get_type());
    REQUIRE(*(functionalDescription.get_gapping()[0].get_shape()) ==
          *(functionalDescription.get_gapping()[1].get_shape()));
    REQUIRE(*(functionalDescription.get_gapping()[0].get_distance_closest_normal_surface()) !=
          *(functionalDescription.get_gapping()[1].get_distance_closest_normal_surface()));
    REQUIRE(functionalDescription.get_gapping()[0].get_length() != functionalDescription.get_gapping()[1].get_length());
    REQUIRE_THAT(*(functionalDescription.get_gapping()[0].get_area()), Catch::Matchers::WithinAbs(*(functionalDescription.get_gapping()[1].get_area()) * 2, 0.2));
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[0] == 0);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[1] != 0);
    REQUIRE((*functionalDescription.get_gapping()[1].get_coordinates())[0] ==
          -(*functionalDescription.get_gapping()[2].get_coordinates())[0]);
}

TEST_CASE("E_55_21_gap_all_columns", "[constructive-model][core][functional-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);
    coreJson["functionalDescription"]["gapping"][1] = coreJson["functionalDescription"]["gapping"][0];
    coreJson["functionalDescription"]["gapping"][2] = coreJson["functionalDescription"]["gapping"][0];

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();

    REQUIRE(functionalDescription.get_gapping().size() == 3u);
    REQUIRE(functionalDescription.get_gapping()[0].get_type() == functionalDescription.get_gapping()[1].get_type());
    REQUIRE(functionalDescription.get_gapping()[0].get_type() == functionalDescription.get_gapping()[2].get_type());
    REQUIRE(*(functionalDescription.get_gapping()[0].get_shape()) ==
          *(functionalDescription.get_gapping()[1].get_shape()));
    REQUIRE(*(functionalDescription.get_gapping()[0].get_distance_closest_normal_surface()) ==
          *(functionalDescription.get_gapping()[1].get_distance_closest_normal_surface()));
    REQUIRE(functionalDescription.get_gapping()[0].get_length() == functionalDescription.get_gapping()[1].get_length());
    REQUIRE_THAT(*(functionalDescription.get_gapping()[0].get_area()), Catch::Matchers::WithinAbs(*(functionalDescription.get_gapping()[1].get_area()) * 2, 0.2));
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[0] == 0);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[1] == 0);
    REQUIRE((*functionalDescription.get_gapping()[1].get_coordinates())[0] ==
          -(*functionalDescription.get_gapping()[2].get_coordinates())[0]);
}

TEST_CASE("E_55_21_central_distributed_gap_even", "[constructive-model][core][functional-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);
    coreJson["functionalDescription"]["gapping"].push_back(coreJson["functionalDescription"]["gapping"][0]);

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();

    REQUIRE(functionalDescription.get_gapping().size() == 4u);
    REQUIRE(functionalDescription.get_gapping()[0].get_type() == functionalDescription.get_gapping()[1].get_type());
    REQUIRE(functionalDescription.get_gapping()[0].get_type() != functionalDescription.get_gapping()[2].get_type());
    REQUIRE(*(functionalDescription.get_gapping()[0].get_shape()) ==
          *(functionalDescription.get_gapping()[1].get_shape()));
    REQUIRE(*(functionalDescription.get_gapping()[0].get_distance_closest_normal_surface()) ==
          *(functionalDescription.get_gapping()[1].get_distance_closest_normal_surface()));
    REQUIRE(*(functionalDescription.get_gapping()[0].get_distance_closest_normal_surface()) !=
          *(functionalDescription.get_gapping()[2].get_distance_closest_normal_surface()));
    REQUIRE(functionalDescription.get_gapping()[0].get_length() == functionalDescription.get_gapping()[1].get_length());
    REQUIRE(functionalDescription.get_gapping()[0].get_length() != functionalDescription.get_gapping()[2].get_length());
    REQUIRE_THAT(*(functionalDescription.get_gapping()[0].get_area()), Catch::Matchers::WithinAbs(*(functionalDescription.get_gapping()[1].get_area()), 0.2));
    REQUIRE_THAT(*(functionalDescription.get_gapping()[0].get_area()), Catch::Matchers::WithinAbs(*(functionalDescription.get_gapping()[2].get_area()) * 2, 0.2));
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[0] ==
          (*functionalDescription.get_gapping()[1].get_coordinates())[0]);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[1] ==
          -(*functionalDescription.get_gapping()[1].get_coordinates())[1]);
    REQUIRE((*functionalDescription.get_gapping()[2].get_coordinates())[1] == 0);
    REQUIRE((*functionalDescription.get_gapping()[2].get_coordinates())[0] ==
          -(*functionalDescription.get_gapping()[3].get_coordinates())[0]);
}

TEST_CASE("E_55_21_central_distributed_gap_odd", "[constructive-model][core][functional-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);
    coreJson["functionalDescription"]["gapping"].push_back(coreJson["functionalDescription"]["gapping"][0]);
    coreJson["functionalDescription"]["gapping"].push_back(coreJson["functionalDescription"]["gapping"][0]);

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();

    REQUIRE(functionalDescription.get_gapping().size() == 5u);
    REQUIRE(functionalDescription.get_gapping()[0].get_type() == functionalDescription.get_gapping()[1].get_type());
    REQUIRE(functionalDescription.get_gapping()[0].get_type() == functionalDescription.get_gapping()[2].get_type());
    REQUIRE(functionalDescription.get_gapping()[0].get_type() != functionalDescription.get_gapping()[3].get_type());
    REQUIRE(*(functionalDescription.get_gapping()[0].get_shape()) ==
          *(functionalDescription.get_gapping()[1].get_shape()));
    REQUIRE(*(functionalDescription.get_gapping()[1].get_distance_closest_normal_surface()) >
          *(functionalDescription.get_gapping()[0].get_distance_closest_normal_surface()));
    REQUIRE(*(functionalDescription.get_gapping()[1].get_distance_closest_normal_surface()) >
          *(functionalDescription.get_gapping()[2].get_distance_closest_normal_surface()));
    REQUIRE(*(functionalDescription.get_gapping()[1].get_distance_closest_normal_surface()) <
          *(functionalDescription.get_gapping()[3].get_distance_closest_normal_surface()));
    REQUIRE(functionalDescription.get_gapping()[0].get_length() == functionalDescription.get_gapping()[1].get_length());
    REQUIRE(functionalDescription.get_gapping()[0].get_length() == functionalDescription.get_gapping()[2].get_length());
    REQUIRE(functionalDescription.get_gapping()[0].get_length() != functionalDescription.get_gapping()[3].get_length());
    REQUIRE_THAT(*(functionalDescription.get_gapping()[0].get_area()), Catch::Matchers::WithinAbs(*(functionalDescription.get_gapping()[1].get_area()), 0.2));
    REQUIRE_THAT(*(functionalDescription.get_gapping()[0].get_area()), Catch::Matchers::WithinAbs(*(functionalDescription.get_gapping()[2].get_area()), 0.2));
    REQUIRE_THAT(*(functionalDescription.get_gapping()[0].get_area()), Catch::Matchers::WithinAbs(*(functionalDescription.get_gapping()[3].get_area()) * 2, 0.2));
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[0] ==
          (*functionalDescription.get_gapping()[1].get_coordinates())[0]);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[0] ==
          (*functionalDescription.get_gapping()[2].get_coordinates())[0]);
    REQUIRE((*functionalDescription.get_gapping()[1].get_coordinates())[1] == 0);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[1] ==
          -(*functionalDescription.get_gapping()[2].get_coordinates())[1]);
    REQUIRE((*functionalDescription.get_gapping()[3].get_coordinates())[1] == 0);
    REQUIRE((*functionalDescription.get_gapping()[3].get_coordinates())[0] ==
          -(*functionalDescription.get_gapping()[4].get_coordinates())[0]);
}

TEST_CASE("Test_Core_Functional_Description_Web_0", "[constructive-model][core][functional-description][bug]") {
    auto coreJson = json::parse(
        ""
        "{\"name\": \"default\", \"functionalDescription\": {\"gapping\": [], \"material\": \"3C97\", \"shape\": "
        "{\"family\": \"pm\", \"type\": \"custom\", \"aliases\": [], \"dimensions\": {\"A\": 0.1118, \"B\": "
        "0.046299999999999994, \"C\": 0.045, \"D\": 0.0319, \"E\": 0.08979999999999999, \"F\": 0.0286, \"G\": "
        "0.052, \"H\": 0.0056, \"b\": 0.0058, \"t\": 0.004200000000000001}, \"familySubtype\": \"2\", \"name\": "
        "\"Custom\"}, \"type\": \"two-piece set\", \"numberStacks\": 1}}"
        "");

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();
    // Repro point: construction must fully process the core (these were segfault/crash repros).
    REQUIRE(core.get_processed_description());
    auto effectiveParameters = core.get_processed_description()->get_effective_parameters();
    CHECK(effectiveParameters.get_effective_area() > 0);
    CHECK(effectiveParameters.get_effective_length() > 0);
    CHECK(effectiveParameters.get_effective_volume() > 0);
}

TEST_CASE("Test_Core_Functional_Description_Web_1", "[constructive-model][core][functional-description][bug]") {
    // Tests that a missaligned gapping get recalculated
    auto coreJson = json::parse(
        "{\"name\": \"default\", \"functionalDescription\": {\"gapping\": [{\"area\": 0.000123, \"coordinates\": "
        "[0.0, 0.0, 0.0], \"distanceClosestNormalSurface\": 0.01455, \"length\": 0.0001, \"sectionDimensions\": "
        "[0.0125, 0.0125], \"shape\": \"round\", \"type\": \"subtractive\"}, {\"area\": 6.2e-05, \"coordinates\": "
        "[0.017301, 0.0005, 0.0], \"distanceClosestNormalSurface\": 0.014598, \"length\": 5e-06, "
        "\"sectionDimensions\": [0.004501, 0.0125], \"shape\": \"irregular\", \"type\": \"residual\"}, {\"area\": "
        "6.2e-05, \"coordinates\": [-0.017301, 0.0, 0.0], \"distanceClosestNormalSurface\": 0.014598, \"length\": "
        "5e-06, \"sectionDimensions\": [0.004501, 0.0125], \"shape\": \"irregular\", \"type\": \"residual\"}], "
        "\"material\": \"3C97\", \"numberStacks\": 1, \"shape\": {\"aliases\": [], \"dimensions\": {\"A\": 0.0125, "
        "\"B\": 0.0064, \"C\": 0.0088, \"D\": 0.0046, \"E\": 0.01, \"F\": 0.0043, \"G\": 0.0, \"H\": 0.0, \"K\": "
        "0.0023}, \"family\": \"ep\", \"familySubtype\": \"1\", \"name\": \"Custom\", \"type\": \"custom\"}, "
        "\"type\": \"two-piece set\"}, \"geometricalDescription\": null, \"processedDescription\": null}");

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();

    REQUIRE(functionalDescription.get_gapping().size() == 2u);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[0] == 0);
    // ABT #644: this used to require [1] == 0. A single ground gap is machined into ONE half --
    // grinding one piece by the whole gap is cheaper than grinding two by half each -- so it spans
    // 0..length and its centre sits at +length/2, here 0.0001/2. The old expectation came from the
    // distributed branch, which a bare one-gap list used to fall through to; it contradicted
    // TestCore.cpp's own E_55_21_central_gap (which requires [1] != 0) and
    // E_19_8_5_Geometrical_Description (which requires exactly one machined half-set).
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[1] == 0.0001 / 2);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[2] == 0);

    REQUIRE((*functionalDescription.get_gapping()[1].get_coordinates())[0] == 0);
    REQUIRE((*functionalDescription.get_gapping()[1].get_coordinates())[1] == 0);
    REQUIRE((*functionalDescription.get_gapping()[1].get_coordinates())[2] != 0);
}

TEST_CASE("Test_Core_Functional_Description_Web_2", "[constructive-model][core][functional-description][bug]") {
    // Tests that a distributed but aligned gapping does not get recalculated
    auto coreJson = json::parse(
        "{\"name\": \"default\", \"functionalDescription\": {\"gapping\": [{\"area\": 1.5e-05, \"coordinates\": "
        "[0.0, 0.0, 0.0], \"distanceClosestNormalSurface\": 0.0041, \"length\": 0.001, \"sectionDimensions\": "
        "[0.0043, 0.0043], \"shape\": \"round\", \"type\": \"subtractive\"}, {\"area\": 1.5e-05, \"coordinates\": "
        "[0.0, 0.001, 0.0], \"distanceClosestNormalSurface\": 0.0041, \"length\": 0.001, \"sectionDimensions\": "
        "[0.0043, 0.0043], \"shape\": \"round\", \"type\": \"subtractive\"}, {\"area\": 8.8e-05, \"coordinates\": "
        "[0.0, 0.0, -0.005751], \"distanceClosestNormalSurface\": 0.004598, \"length\": 5e-06, "
        "\"sectionDimensions\": [0.058628, 0.001501], \"shape\": \"irregular\", \"type\": \"residual\"}"
        "], \"material\": \"3C97\", \"numberStacks\": 1, \"shape\": {\"aliases\": [], \"dimensions\": "
        "{\"A\": 0.0125, \"B\": 0.0064, \"C\": 0.0088, \"D\": 0.0046, \"E\": 0.01, \"F\": 0.0043, \"G\": 0.000, "
        "\"H\": 0.0, \"K\": 0.0023}, \"family\": \"ep\", \"familySubtype\": \"1\", \"name\": \"Custom\", \"type\": "
        "\"custom\"}, \"type\": \"two-piece set\"}, \"geometricalDescription\": null, \"processedDescription\": "
        "null}");

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();

    REQUIRE(functionalDescription.get_gapping().size() == 3u);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[0] == 0);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[1] == 0);
    REQUIRE((*functionalDescription.get_gapping()[0].get_coordinates())[2] == 0);

    REQUIRE((*functionalDescription.get_gapping()[1].get_coordinates())[0] == 0);
    REQUIRE((*functionalDescription.get_gapping()[1].get_coordinates())[1] != 0);
    REQUIRE((*functionalDescription.get_gapping()[1].get_coordinates())[2] == 0);

    REQUIRE((*functionalDescription.get_gapping()[2].get_coordinates())[0] == 0);
    REQUIRE((*functionalDescription.get_gapping()[2].get_coordinates())[1] == 0);
    REQUIRE((*functionalDescription.get_gapping()[2].get_coordinates())[2] != 0);
}

TEST_CASE("Test_Core_Functional_Description_Web_3", "[constructive-model][core][functional-description][bug]") {
    // Check for segmentation fault
    auto coreJson = json::parse(
        "{\"name\": \"default\", \"functionalDescription\": {\"gapping\": [{\"area\": 1.5e-05, \"coordinates\": "
        "[0.0, 0.0, 0.0], \"distanceClosestNormalSurface\": 0.00455, \"length\": 0.0001, \"sectionDimensions\": "
        "[0.0043, 0.0043], \"shape\": \"round\", \"type\": \"subtractive\"}, {\"area\": 8.8e-05, \"coordinates\": "
        "[0.0, 0.0, -0.005751], \"distanceClosestNormalSurface\": 0.004598, \"length\": 5e-06, "
        "\"sectionDimensions\": [0.058628, 0.001501], \"shape\": \"irregular\", \"type\": \"residual\"}], "
        "\"material\": \"3C97\", \"numberStacks\": 1, \"shape\": {\"aliases\": [], \"dimensions\": {\"A\": 0.101, "
        "\"B\": 0.076, \"C\": 0.03, \"D\": 0.048, \"E\": 0.044, \"G\": 0.0, \"H\": 0.0}, \"family\": \"u\", "
        "\"familySubtype\": \"1\", \"name\": \"Custom\", \"type\": \"custom\"}, \"type\": \"two-piece set\"}, "
        "\"geometricalDescription\": null, \"processedDescription\": null}");

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();
    // Repro point: construction must fully process the core (these were segfault/crash repros).
    REQUIRE(core.get_processed_description());
    auto effectiveParameters = core.get_processed_description()->get_effective_parameters();
    CHECK(effectiveParameters.get_effective_area() > 0);
    CHECK(effectiveParameters.get_effective_length() > 0);
    CHECK(effectiveParameters.get_effective_volume() > 0);
}

TEST_CASE("Test_Core_Functional_Description_Web_4", "[constructive-model][core][functional-description][bug]") {
    // Check for segmentation fault
    auto coreJson = json::parse(
        "{\"name\": \"default\", \"functionalDescription\": {\"gapping\": [{\"area\": 0.000175, \"coordinates\": "
        "[0.0, -0.0124, 0.0], \"distanceClosestNormalSurface\": 0.0119, \"length\": 0.001, \"sectionDimensions\": "
        "[0.0149, 0.0149], \"shape\": \"round\", \"type\": \"subtractive\"}, {\"area\": 0.000175, \"coordinates\": "
        "[0.0, 0.0, 0.0], \"distanceClosestNormalSurface\": 0.024301, \"length\": 0.002, \"sectionDimensions\": "
        "[0.0149, 0.0149], \"shape\": \"round\", \"type\": \"subtractive\"}, {\"area\": 0.000175, \"coordinates\": "
        "[0.0, 0.0124, 0.0], \"distanceClosestNormalSurface\": 0.011901, \"length\": 0.002, \"sectionDimensions\": "
        "[0.0149, 0.0149], \"shape\": \"round\", \"type\": \"subtractive\"}, {\"area\": 0.000136, \"coordinates\": "
        "[0.0344, 0.0, 0.0], \"distanceClosestNormalSurface\": 0.0248, \"length\": 5e-06, \"sectionDimensions\": "
        "[0.0091, 0.0149], \"shape\": \"rectangular\", \"type\": \"residual\"}], \"material\": \"3C97\", "
        "\"numberStacks\": 1, \"shape\": {\"aliases\": [], \"dimensions\": {\"A\": 0.038700000000000005, \"B\": "
        "0.0352, \"C\": 0.0149, \"D\": 0.0248, \"G\": 0.0, \"H\": 0.0091}, \"family\": \"ur\", \"familySubtype\": "
        "\"1\", \"name\": \"Custom\", \"type\": \"custom\"}, \"type\": \"two-piece set\"}, "
        "\"geometricalDescription\": null, \"processedDescription\": null}");

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();
    // Repro point: construction must fully process the core (these were segfault/crash repros).
    REQUIRE(core.get_processed_description());
    auto effectiveParameters = core.get_processed_description()->get_effective_parameters();
    CHECK(effectiveParameters.get_effective_area() > 0);
    CHECK(effectiveParameters.get_effective_length() > 0);
    CHECK(effectiveParameters.get_effective_volume() > 0);
}

TEST_CASE("Test_Core_Functional_Description_Web_5", "[constructive-model][core][functional-description][bug]") {
    // Check for segmentation fault
    auto coreJson = json::parse(
        "{\"name\": \"dummy\", \"functionalDescription\": {\"gapping\": [{\"length\": 0.001, \"type\": "
        "\"subtractive\"}, {\"length\": 0.002, \"type\": \"subtractive\"}, {\"length\": 0.002, \"type\": "
        "\"subtractive\"}, {\"length\": 0.00005, \"type\": \"residual\"}, {\"length\": 0.00005, \"type\": "
        "\"residual\"}], \"material\": \"N97\", \"numberStacks\": 1, \"shape\": {\"aliases\": [], \"dimensions\": "
        "{\"A\": 0.0112, \"B\": 0.0052, \"C\": 0.0045000000000000005, \"D\": 0.0036, \"E\": 0.008150000000000001, "
        "\"F\": 0.0038, \"G\": 0.0058, \"H\": 0.0020499999999999997, \"J\": 0.009600000000000001, \"R\": 0.0003}, "
        "\"family\": \"rm\", \"familySubtype\": \"3\", \"magneticCircuit\": \"open\", \"name\": \"RM 4\", "
        "\"type\": \"standard\"}, \"type\": \"two-piece set\"}}");

    // ABT #1190: this web repro asks for 1 + 2 + 2 mm of DISTRIBUTED gap down the 7.2 mm central
    // column of an RM 4. The three centres land at -1.8 / 0 / +1.8 mm, so the 2 mm gap at
    // +1.8 mm spans 0.8..2.8 mm and eats 0.2 mm of the 2 mm gap at 0, which spans -1..+1 mm.
    // That gapping is not machinable and MKF used to emit it anyway (the fit check only looked
    // at the FIRST gap's 1 mm, which fits easily). The repro this test exists for is the
    // SEGFAULT, and a named refusal is not a segfault: the case is kept, asserting the refusal
    // and naming the overlapping pair, plus the same core with a gapping that does fit so the
    // original "construction fully processes the core" path stays covered.
    std::string message = "no exception";
    try {
        Core core(coreJson, true);
        (void)core;
    }
    catch (const std::exception& exception) {
        message = exception.what();
    }
    UNSCOPED_INFO(message);
    CHECK(message.find("overlap") != std::string::npos);
    CHECK(message.find("index 1") != std::string::npos);
    CHECK(message.find("index 2") != std::string::npos);

    // 1 + 1 + 1 mm in the same column: centres 1.8 mm apart, gaps 1 mm long, so nothing overlaps.
    auto fittingCoreJson = coreJson;
    fittingCoreJson["functionalDescription"]["gapping"][1]["length"] = 0.001;
    fittingCoreJson["functionalDescription"]["gapping"][2]["length"] = 0.001;
    Core core(fittingCoreJson, true);
    auto functionalDescription = core.get_functional_description();
    REQUIRE(functionalDescription.get_gapping().size() == 5u);
    for (auto& gap : functionalDescription.get_gapping()) {
        CHECK(gap.get_area().has_value());
    }
}

TEST_CASE("Test_Core_Functional_Description_Web_6", "[constructive-model][core][functional-description][bug]") {
    // Check for segmentation fault
    auto coreJson = json::parse(
        "{\"name\": \"My Core test 2\", \"functionalDescription\": {\"gapping\": [{\"area\": 0.000199, "
        "\"coordinates\": [0.0, 0.0005, 0.0], \"distanceClosestNormalSurface\": 0.0064, "
        "\"distanceClosestParallelSurface\": 0.0072499999999999995, \"length\": 0.001, \"sectionDimensions\": "
        "[0.015901, 0.015901], \"shape\": \"round\", \"type\": \"subtractive\"}, {\"area\": 0.000123, "
        "\"coordinates\": [0.0165, 0.0, 0.0], \"distanceClosestNormalSurface\": 0.007396, "
        "\"distanceClosestParallelSurface\": 0.0072499999999999995, \"length\": 1e-05, \"sectionDimensions\": "
        "[0.0026, 0.047308], \"shape\": \"irregular\", \"type\": \"residual\"}, {\"area\": 0.000123, "
        "\"coordinates\": [-0.0165, 0.0, 0.0], \"distanceClosestNormalSurface\": 0.007396, "
        "\"distanceClosestParallelSurface\": 0.0072499999999999995, \"length\": 1e-05, \"sectionDimensions\": "
        "[0.0026, 0.047308], \"shape\": \"irregular\", \"type\": \"residual\"}], \"material\": \"N92\", "
        "\"numberStacks\": 1, \"shape\": {\"aliases\": [], \"dimensions\": {\"A\": 0.0577, \"B\": "
        "0.028399999999999998, \"C\": 0.0155, \"D\": 0.016, \"H\": 0.01590}, \"family\": \"ur\", "
        "\"familySubtype\": \"2\", \"magneticCircuit\": null, \"name\": \"UR 57/28/16\", \"type\": \"standard\"}, "
        "\"type\": \"two-piece set\"}, \"geometricalDescription\": null, \"processedDescription\": null}");

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();
    REQUIRE(functionalDescription.get_gapping().size() == 2u);
}

TEST_CASE("Test_Core_Functional_Description_Web_7", "[constructive-model][core][functional-description][bug]") {
    // Check for segmentation fault
    auto coreJson = json::parse(R"({"name":"My Core","functionalDescription":{"coating":null,"gapping":[{"area":0.000057,"coordinates":[0,0,0],"distanceClosestNormalSurface":0.010097499999999999,"distanceClosestParallelSurface":0.005050000000000001,"length":0.000005,"sectionDimensions":[0.0085,0.0085],"shape":"round","type":"residual"},{"area":0.000028,"coordinates":[0.01075,0,0],"distanceClosestNormalSurface":0.010097499999999999,"distanceClosestParallelSurface":0.005050000000000001,"length":0.000005,"sectionDimensions":[0.0029,0.0085],"shape":"irregular","type":"residual"},{"area":0.000028,"coordinates":[-0.01075,0,0],"distanceClosestNormalSurface":0.010097499999999999,"distanceClosestParallelSurface":0.005050000000000001,"length":0.000005,"sectionDimensions":[0.0029,0.0085],"shape":"irregular","type":"residual"}],"material":"3C97","numberStacks":1,"shape":{"aliases":[],"dimensions":{"A":0.0576,"B":0.028399999999999998,"C":0.0155,"D":0.016,"H":0.0159,"G":0},"family":"ur","familySubtype":"2","name":"UR 57/28/16","type":"standard"},"type":"twoPieceSet"}})");

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();
    REQUIRE(functionalDescription.get_gapping().size() == 2u);
}

TEST_CASE("Test_Core_Functional_Description_Web_8", "[constructive-model][core][functional-description][bug]") {
    // Check for segmentation fault
    auto coreJson = json::parse(R"({"functionalDescription": {"type": "twoPieceSet", "material": "3C97", "shape": "U 80/150/30", "gapping": [{"length": 0.003, "type": "additive", "coordinates": [0, 0, 0 ] }, {"length": 0.003, "type": "additive", "coordinates": [0.0595, 0, 0 ] } ], "numberStacks": 1 }, "name": "My Core", "geometricalDescription": null, "processedDescription": null })");

    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();
    REQUIRE(functionalDescription.get_gapping().size() == 2u);
}

TEST_CASE("Test_Core_Functional_Description_Web_9", "[constructive-model][core][functional-description][bug]") {
    Core core = json::parse(R"({"distributorsInfo":[{"cost":1.17,"country":"USA","distributedArea":"International","email":null,"link":"https://www.digikey.com/en/products/detail/ferroxcube/E18-4-10-R-3F36/7041469","name":"Digi-Key","phone":null,"quantity":7063,"reference":"1779-1009-ND","updatedAt":"05/10/2023"},{"cost":null,"country":"UK","distributedArea":"International","email":null,"link":"https://www.shop.gatewaycando.com/magnetics/cores","name":"Gateway","phone":null,"quantity":5,"reference":"E18/4/10/R-3F36","updatedAt":"05/10/2023"}],"functionalDescription":{"coating":null,"gapping":[{"area":0.00004,"coordinates":[0,0,0],"distanceClosestNormalSurface":0.0019975,"distanceClosestParallelSurface":0.005,"length":0.000005,"sectionDimensions":[0.004,0.01],"shape":"rectangular","type":"residual"},{"area":0.000021,"coordinates":[0.008,0,0],"distanceClosestNormalSurface":0.0019975,"distanceClosestParallelSurface":0.005,"length":0.000005,"sectionDimensions":[0.002001,0.01],"shape":"rectangular","type":"residual"},{"area":0.000021,"coordinates":[-0.008,0,0],"distanceClosestNormalSurface":0.0019975,"distanceClosestParallelSurface":0.005,"length":0.000005,"sectionDimensions":[0.002001,0.01],"shape":"rectangular","type":"residual"}],"material":{"bhCycle":null,"coerciveForce":[{"magneticField":32,"magneticFluxDensity":0,"temperature":100},{"magneticField":37,"magneticFluxDensity":0,"temperature":25}],"curieTemperature":230,"density":4750,"family":"3F","heatCapacity":{"excludeMaximum":null,"excludeMinimum":null,"maximum":800,"minimum":700,"nominal":null},"heatConductivity":{"excludeMaximum":null,"excludeMinimum":null,"maximum":5,"minimum":3.5,"nominal":null},"manufacturerInfo":{"cost":null,"datasheetUrl":null,"family":null,"name":"Ferroxcube","reference":null,"status":null},"material":"ferrite","name":"3F36","permeability":{"amplitude":null,"initial":[{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-40,"tolerance":null,"value":1577},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-30,"tolerance":null,"value":1590},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-20,"tolerance":null,"value":1611},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":-10,"tolerance":null,"value":1633},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":0,"tolerance":null,"value":1657},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":10,"tolerance":null,"value":1683},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":20,"tolerance":null,"value":1710},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":30,"tolerance":null,"value":1767},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":40,"tolerance":null,"value":1792},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":50,"tolerance":null,"value":1818},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":60,"tolerance":null,"value":1842},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":70,"tolerance":null,"value":1780},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":80,"tolerance":null,"value":1794},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":90,"tolerance":null,"value":1807},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":100,"tolerance":null,"value":1818},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":110,"tolerance":null,"value":1893},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":120,"tolerance":null,"value":1897},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":130,"tolerance":null,"value":1901},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":140,"tolerance":null,"value":1907},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":150,"tolerance":null,"value":1848},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":160,"tolerance":null,"value":1855},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":170,"tolerance":null,"value":1865},{"frequency":10000,"magneticFieldDcBias":null,"magneticFluxDensityPeak":null,"modifiers":null,"temperature":180,"tolerance":null,"value":1878}]},"remanence":[{"magneticField":0,"magneticFluxDensity":0.105,"temperature":100},{"magneticField":0,"magneticFluxDensity":0.125,"temperature":25}],"resistivity":[{"temperature":25,"value":12}],"saturation":[{"magneticField":1200,"magneticFluxDensity":0.42,"temperature":100},{"magneticField":1200,"magneticFluxDensity":0.52,"temperature":25}],"type":"commercial","volumetricLosses":{"default":[{"a":null,"b":null,"c":null,"coefficients":{"excessLossesCoefficient":1.82280296e-20,"resistivityFrequencyCoefficient":4.25672064e-28,"resistivityMagneticFluxDensityCoefficient":14.7587264,"resistivityOffset":6.465016450000001e-17,"resistivityTemperatureCoefficient":5.84938089e-16},"d":null,"method":"roshen","ranges":null,"referenceVolumetricLosses":null},{"a":null,"b":null,"c":null,"coefficients":null,"d":null,"method":"steinmetz","ranges":[{"alpha":1.43902,"beta":3.26718,"ct0":1.232717265,"ct1":0.010783518,"ct2":0.00008394600000000001,"k":6.83,"maximumFrequency":499999,"minimumFrequency":100000},{"alpha":2.19515,"beta":2.71986,"ct0":1.28161335,"ct1":0.011719438,"ct2":0.0000892639,"k":0.00011249900000000001,"maximumFrequency":800000,"minimumFrequency":500000},{"alpha":2.61053,"beta":2.49772,"ct0":1.010843873,"ct1":0.006141983,"ct2":0.0000611871,"k":2.23928e-7,"maximumFrequency":1200000,"minimumFrequency":800000}],"referenceVolumetricLosses":null}]}},"numberStacks":1,"shape":{"aliases":["ELP 18/4/10","E 18/4/10/R","E18/4","E18/8"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.01835,"minimum":0.017650000000000002,"nominal":null},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0041,"minimum":0.0039000000000000003,"nominal":null},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0102,"minimum":0.0098,"nominal":null},"D":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0021000000000000003,"minimum":0.0019,"nominal":null},"E":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0143,"minimum":0.0137,"nominal":null},"F":{"excludeMaximum":null,"excludeMinimum":null,"maximum":0.0041,"minimum":0.0039000000000000003,"nominal":null}},"family":"planarE","familySubtype":null,"magneticCircuit":"open","name":"E 18/4/10/R","type":"standard"},"type":"twoPieceSet"},"geometricalDescription":null,"manufacturerInfo":{"cost":null,"datasheetUrl":null,"family":null,"name":"Ferroxcube","reference":"E18/4/10/R-3F36","status":"production"},"name":"E 18/4/10/R - 3F36 - Ungapped","processedDescription":{"columns":[{"area":0.00004,"coordinates":[0,0,0],"depth":0.01,"height":0.004,"minimumDepth":null,"minimumWidth":null,"shape":"rectangular","type":"central","width":0.004},{"area":0.000021,"coordinates":[0.008,0,0],"depth":0.01,"height":0.004,"minimumDepth":null,"minimumWidth":null,"shape":"rectangular","type":"lateral","width":0.002001},{"area":0.000021,"coordinates":[-0.008,0,0],"depth":0.01,"height":0.004,"minimumDepth":null,"minimumWidth":null,"shape":"rectangular","type":"lateral","width":0.002001}],"depth":0.01,"effectiveParameters":{"effectiveArea":0.00004,"effectiveLength":0.024283185307179586,"effectiveVolume":9.713274122871836e-7,"minimumArea":0.00004},"height":0.008,"width":0.018000000000000002,"windingWindows":[{"angle":null,"area":0.00002,"coordinates":[0.002,0],"height":0.004,"radialHeight":null,"width":0.005}]}})");

    auto magneticFluxDensity = core.get_magnetic_flux_density_saturation(25.0, false);
    double expectedMagneticFluxDensity = 0.52;

    REQUIRE_THAT(expectedMagneticFluxDensity, Catch::Matchers::WithinAbs(magneticFluxDensity, expectedMagneticFluxDensity * maximumError));

    magneticFluxDensity = core.get_magnetic_flux_density_saturation(125.0, false);
    // Past its 100 C point 3F36's B_sat falls towards its 230 C Curie point with the mean-field law (ABT #2885, MKF
    // bec23a44): 0.42 sqrt((230 - 125) / (230 - 100)) = 0.3775 T. It was the table's end slope, 0.40 T. Re-pinned with
    // Alf's yes, 2026-12-05.
    expectedMagneticFluxDensity = 0.42 * std::sqrt((230.0 - 125.0) / (230.0 - 100.0));
    REQUIRE_THAT(expectedMagneticFluxDensity, Catch::Matchers::WithinAbs(magneticFluxDensity, expectedMagneticFluxDensity * maximumError));
}

TEST_CASE("Test_Core_Functional_Description_Web_10", "[constructive-model][core][functional-description][bug]") {
    auto coreJson = json::parse(R"({"distributorsInfo":[],"functionalDescription":{"coating":null,"gapping":[{"area":0.00003,"coordinates":[0,0,0],"distanceClosestNormalSurface":0.007198,"distanceClosestParallelSurface":0.00435,"length":0.000005,"sectionDimensions":[0.0057,0.0051],"shape":"rectangular","type":"residual"},{"area":0.000015,"coordinates":[0.008625,0,0],"distanceClosestNormalSurface":0.007198,"distanceClosestParallelSurface":0.00435,"length":0.000005,"sectionDimensions":[0.00285,0.0051],"shape":"rectangular","type":"residual"},{"area":0.000015,"coordinates":[-0.008625,0,0],"distanceClosestNormalSurface":0.007198,"distanceClosestParallelSurface":0.00435,"length":0.000005,"sectionDimensions":[0.00285,0.0051],"shape":"rectangular","type":"residual"}],"material":"3C90","numberStacks":1,"shape":{"aliases":["R 140/103/25"],"dimensions":{"A":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.14},"B":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.103},"C":{"excludeMaximum":null,"excludeMinimum":null,"maximum":null,"minimum":null,"nominal":0.025}},"family":"t","familySubtype":null,"magneticCircuit":"closed","name":"T 140/103/25","type":"standard"},"type":"twoPieceSet"},"geometricalDescription":null,"manufacturerInfo":{"cost":null,"datasheetUrl":"https://ferroxcube.com/upload/media/product/file/Pr_ds/E20_10_5.pdf","family":null,"name":"Ferroxcube","orderCode":null,"reference":"E20/10/5-3C90","status":"production"},"name":"E 20/10/5 - 3C90 - Ungapped","processedDescription":null})");
    SKIP("Test needs investigation");
    Core core(coreJson, true);
}

TEST_CASE("Missing_Core_Hermes", "[constructive-model][core][functional-description][bug]") {
    // Check for segmentation fault
    auto coreJson = json::parse(R"({"functionalDescription": {"gapping": [], "material": "3C91", "numberStacks": 1, "shape": "P 11/7/I", "type": "twoPieceSet"}, "name": "temp"})");
    Core core(coreJson, true);

    auto functionalDescription = core.get_functional_description();
    // Repro point: construction must fully process the core (these were segfault/crash repros).
    REQUIRE(core.get_processed_description());
    auto effectiveParameters = core.get_processed_description()->get_effective_parameters();
    CHECK(effectiveParameters.get_effective_area() > 0);
    CHECK(effectiveParameters.get_effective_length() > 0);
    CHECK(effectiveParameters.get_effective_volume() > 0);
}

TEST_CASE("Test_Core_Standard_Shape_Reference_By_Object", "[constructive-model][core][functional-description][bug]") {
    // ABT #626: a core whose shape is a *reference* to the standard catalog given as a full
    // object ({"type": "standard", "family": <fam>, "name": <catalog name>}, no "dimensions" --
    // legal per core/shape.json, which does not require "dimensions") used to throw "bad
    // optional access" for EVERY family/name, 100% reproduction. Root cause: Core::process_data()
    // only resolved the database lookup when get_shape() held a bare std::string; when it held a
    // CoreShape object instead (this form), the lookup was skipped entirely and
    // CorePiece::factory() received a CoreShape with no "dimensions" map at all, so every
    // per-family builder's `get_shape().get_dimensions().value()` dereferenced a disengaged
    // optional. This mirrors the exact repro reported against PyOM's
    // calculate_core_processed_description (Core(json, false, false, false) +
    // core.process_data()).
    std::vector<std::pair<std::string, std::string>> familyAndName = {
        {"pq", "PQ 26/25"},
        {"etd", "ETD 29"},
        {"rm", "RM 8"},
        {"e", "E 25/13/7"},
        {"ec", "EC 35"},
        {"pq", "PQ27.3/18"},
    };

    for (auto& [family, name] : familyAndName) {
        DYNAMIC_SECTION("Standard shape reference: " << family << " / " << name) {
            json shapeJson = {{"type", "standard"}, {"family", family}, {"name", name}};
            json coreJson;
            coreJson["name"] = "t";
            coreJson["functionalDescription"] = {
                {"type", "twoPieceSet"}, {"material", "3C95"}, {"shape", shapeJson},
                {"gapping", json::array()}, {"numberStacks", 1}};

            Core core(coreJson, false, false, false);
            REQUIRE_NOTHROW(core.process_data());

            REQUIRE(core.get_processed_description());
            auto effectiveParameters = core.get_processed_description()->get_effective_parameters();
            CHECK(effectiveParameters.get_effective_area() > 0);
            CHECK(effectiveParameters.get_effective_length() > 0);
            CHECK(effectiveParameters.get_effective_volume() > 0);
        }
    }
}

TEST_CASE("Test_Core_Initial_Permeability", "[constructive-model][core][functional-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);

    Core core(coreJson, true);

    auto initialPermeability = core.get_initial_permeability(25);
    double expectedInitialPermeability = 2270;

    REQUIRE_THAT(expectedInitialPermeability, Catch::Matchers::WithinAbs(initialPermeability, expectedInitialPermeability * maximumError));

    initialPermeability = core.get_initial_permeability(125);
    expectedInitialPermeability = 3975;
    REQUIRE_THAT(expectedInitialPermeability, Catch::Matchers::WithinAbs(initialPermeability, expectedInitialPermeability * maximumError));
}

TEST_CASE("Test_Core_Effective_Permeability", "[constructive-model][core][functional-description][smoke-test]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);

    Core core(coreJson, true);

    // The expected values are the vendor's mu_e, and the vendor defines mu_e = le / (mu0 Ae R_core) with the
    // IEC 60205 le (C1^2 / C2, corners booked as quarter circles). Since ABT #1766 MKF's processed le carries the
    // field-exact corners (Ae unchanged), so Core::get_effective_permeability, which uses the processed le, is not
    // the vendor's quantity. Compare like with like: the same core reluctance R and processed Ae, with the
    // IEC-convention le of the same shape.
    auto corePiece = CorePiece::factory(std::get<CoreShape>(core.get_functional_description().get_shape()));
    // The piece's IEC le is C1^2 / C2 and its processed (exact) le sits in its partial parameters; the core's le is
    // the piece's times the number of pieces in the path, so scale the core's processed le by the piece's ratio.
    auto [c1, c2, minimumArea] = corePiece->get_shape_constants();
    double pieceIecToExactLengthRatio = (c1 * c1 / c2) / corePiece->get_partial_effective_parameters().get_effective_length();
    auto processedEffectiveParameters = core.get_processed_description().value().get_effective_parameters();
    double iecEffectiveLength = processedEffectiveParameters.get_effective_length() * pieceIecToExactLengthRatio;
    double effectiveArea = processedEffectiveParameters.get_effective_area();
    auto vendorConventionEffectivePermeability = [&](double temperature) {
        return iecEffectiveLength / (core.get_reluctance(temperature) * effectiveArea * Constants().vacuumPermeability);
    };

    auto effectivePermeability = vendorConventionEffectivePermeability(25);
    double expectedEffectivePermeability = 136;

    REQUIRE_THAT(expectedEffectivePermeability, Catch::Matchers::WithinAbs(effectivePermeability, expectedEffectivePermeability * maximumError));

    effectivePermeability = vendorConventionEffectivePermeability(125);
    expectedEffectivePermeability = 139;
    REQUIRE_THAT(expectedEffectivePermeability, Catch::Matchers::WithinAbs(effectivePermeability, expectedEffectivePermeability * maximumError));
}

TEST_CASE("Test_Core_Reluctance", "[constructive-model][core][functional-description]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);

    Core core(coreJson, true);

    auto reluctance = core.get_reluctance(25);
    double expectedReluctance = 1.02e+06;

    REQUIRE_THAT(expectedReluctance, Catch::Matchers::WithinAbs(reluctance, expectedReluctance * maximumError));

    reluctance = core.get_reluctance(125);
    expectedReluctance = 997019;
    REQUIRE_THAT(expectedReluctance, Catch::Matchers::WithinAbs(reluctance, expectedReluctance * maximumError));
}

TEST_CASE("Test_Core_Resistivity", "[constructive-model][core][functional-description][smoke-test]") {
    auto coreFilePath = masPath + "samples/magnetic/core/core_E_55_21_N97_additive.json";
    std::ifstream json_file(coreFilePath);

    auto coreJson = json::parse(json_file);

    Core core(coreJson, true);

    auto resistivity = core.get_resistivity(25);
    double expectedResistivity = 8;

    REQUIRE_THAT(expectedResistivity, Catch::Matchers::WithinAbs(resistivity, expectedResistivity * maximumError));

    resistivity = core.get_resistivity(125);
    expectedResistivity = 8;
    REQUIRE_THAT(expectedResistivity, Catch::Matchers::WithinAbs(resistivity, expectedResistivity * maximumError));
}

TEST_CASE("Toroid_Effective_Parameters_Different_Standards", "[constructive-model][core][effective-parameters][standards]") {
    // Test that powder materials use IEC 63182 and ferrite materials use IEC 60205
    // and that the resulting effective parameters are different
    
    json coreJsonPowder;
    coreJsonPowder["functionalDescription"] = json();
    coreJsonPowder["name"] = "core_T_40_24_16_powder";
    coreJsonPowder["functionalDescription"]["type"] = "toroidal";
    coreJsonPowder["functionalDescription"]["material"] = "Kool Mµ 14";  // Powder material
    coreJsonPowder["functionalDescription"]["shape"] = "T 40/24/16";
    coreJsonPowder["functionalDescription"]["gapping"] = json::array();
    coreJsonPowder["functionalDescription"]["numberStacks"] = 1;
    
    json coreJsonFerrite;
    coreJsonFerrite["functionalDescription"] = json();
    coreJsonFerrite["name"] = "core_T_40_24_16_ferrite";
    coreJsonFerrite["functionalDescription"]["type"] = "toroidal";
    coreJsonFerrite["functionalDescription"]["material"] = "N97";  // Ferrite material
    coreJsonFerrite["functionalDescription"]["shape"] = "T 40/24/16";
    coreJsonFerrite["functionalDescription"]["gapping"] = json::array();
    coreJsonFerrite["functionalDescription"]["numberStacks"] = 1;
    
    // Create cores
    Core corePowder(coreJsonPowder, true);
    Core coreFerrite(coreJsonFerrite, true);
    
    // Verify material types
    REQUIRE(corePowder.resolve_material().get_material() == MAS::MaterialType::POWDER);
    REQUIRE(coreFerrite.resolve_material().get_material() == MAS::MaterialType::FERRITE);
    
    // Get effective parameters
    auto paramsPowder = corePowder.get_processed_description()->get_effective_parameters();
    auto paramsFerrite = coreFerrite.get_processed_description()->get_effective_parameters();
    
    // Verify that effective parameters are calculated
    REQUIRE(paramsPowder.get_effective_area() > 0);
    REQUIRE(paramsPowder.get_effective_length() > 0);
    REQUIRE(paramsPowder.get_effective_volume() > 0);
    REQUIRE(paramsPowder.get_minimum_area() > 0);
    
    REQUIRE(paramsFerrite.get_effective_area() > 0);
    REQUIRE(paramsFerrite.get_effective_length() > 0);
    REQUIRE(paramsFerrite.get_effective_volume() > 0);
    REQUIRE(paramsFerrite.get_minimum_area() > 0);
    
    // The key assertion: parameters should be DIFFERENT between standards
    // IEC 63182 (powder) should give different results than IEC 60205 (ferrite)
    bool areaDifferent = paramsPowder.get_effective_area() != paramsFerrite.get_effective_area();
    bool lengthDifferent = paramsPowder.get_effective_length() != paramsFerrite.get_effective_length();
    bool volumeDifferent = paramsPowder.get_effective_volume() != paramsFerrite.get_effective_volume();
    
    // At least one parameter should be different
    REQUIRE((areaDifferent || lengthDifferent || volumeDifferent));
}

TEST_CASE("Toroid_Effective_Parameters_Match_Maker_Published_IEC_60205", "[constructive-model][core][effective-parameters][abt-1502]") {
    // ABT #1502: a ferrite ring's le/Ae/Ve are the IEC 60205:2016 clause 5.1 ring-core values,
    // the ones the makers publish. The previous mean-circumference form gave Ve 3142 mm3 for
    // 25/15/10 against Ferroxcube's 2944 mm3 (+6.7 %), +3.2 % to +12.6 % across this list.
    // Sources: Ferroxcube "Ferrite toroids" product overview (2008-09-01, CBW378, Ve/Ae);
    // TDK datasheets for the R-series cores (2023, ordering code in the comment, le/Ae/Ve);
    // Fair-Rite toroid product page (Ve only: Ae/le are printed to 2 significant figures).
    // Published values are rounded to 3-4 significant figures; 0.5 % covers that rounding,
    // the old formula misses each one by 3 % or more.
    struct Published {
        std::string shape;
        double effectiveLengthMm;   // 0 when the maker does not publish it
        double effectiveAreaMm2;    // 0 when the maker does not publish it (to 3 digits)
        double effectiveVolumeMm3;
    };
    std::vector<Published> published = {
        // Ferroxcube TN rings (uncoated ferrite dimensions = the name)
        {"T 10/6/4", 0, 7.8, 188},
        {"T 14/9/5", 0, 12.3, 430},
        {"T 16/9.6/6.3", 0, 19.7, 760},
        {"T 23/14/7", 0, 30.9, 1722},
        {"T 25/15/10", 0, 48.9, 2944},
        {"T 50/30/19", 0, 186, 22378},
        {"T 107/65/18", 0, 370, 96000},
        // TDK R-series (B64290L0618, L0632, L0638, L0647, L0058, L0674, A0040, A0730)
        {"T 25.3/14.8/10", 60.07, 51.26, 3079},
        {"T 20/10/7", 43.55, 33.63, 1465},
        {"T 22.1/13.7/6.3", 54.15, 26.17, 1417},
        {"T 29.5/19/14.9", 73.78, 76.98, 5680},
        {"T 34/20.5/10", 82.06, 66.08, 5423},
        {"T 36/23/15", 89.65, 95.89, 8597},
        {"T 58.3/40.8/17.6", 152.4, 152.4, 23230},
        {"T 87/54.3/13.5", 213.9, 216.7, 46360},
        // Fair-Rite 5978007601 (22.1 x 13.7 x 12.7 mm, Ve 2.83 cm3)
        {"T 22.1/13.7/12.7", 0, 0, 2830},
    };
    const double relativeTolerance = 0.005;

    for (const auto& ring : published) {
        json coreJson;
        coreJson["functionalDescription"] = json();
        coreJson["name"] = "abt1502 " + ring.shape;
        coreJson["functionalDescription"]["type"] = "toroidal";
        coreJson["functionalDescription"]["material"] = "N97";
        coreJson["functionalDescription"]["shape"] = ring.shape;
        coreJson["functionalDescription"]["gapping"] = json::array();
        coreJson["functionalDescription"]["numberStacks"] = 1;
        Core core(coreJson, true);
        REQUIRE(core.resolve_material().get_material() == MAS::MaterialType::FERRITE);

        auto effectiveParameters = core.get_processed_description()->get_effective_parameters();
        INFO(ring.shape << ": le " << effectiveParameters.get_effective_length() * 1e3 << " mm, Ae "
             << effectiveParameters.get_effective_area() * 1e6 << " mm2, Ve "
             << effectiveParameters.get_effective_volume() * 1e9 << " mm3");
        CHECK_THAT(effectiveParameters.get_effective_volume() * 1e9,
                   Catch::Matchers::WithinRel(ring.effectiveVolumeMm3, relativeTolerance));
        if (ring.effectiveAreaMm2 > 0) {
            CHECK_THAT(effectiveParameters.get_effective_area() * 1e6,
                       Catch::Matchers::WithinRel(ring.effectiveAreaMm2, relativeTolerance));
        }
        if (ring.effectiveLengthMm > 0) {
            CHECK_THAT(effectiveParameters.get_effective_length() * 1e3,
                       Catch::Matchers::WithinRel(ring.effectiveLengthMm, relativeTolerance));
        }
    }
}

TEST_CASE("Toroid_Effective_Parameters_Reject_Degenerate_Rings", "[constructive-model][core][effective-parameters][abt-1502]") {
    // Inner diameter at or above the outer one has no ring cross-section: the IEC 60205
    // logarithm is 0 or negative. That must throw, never produce effective parameters.
    for (auto [outerDiameter, innerDiameter, height] : std::vector<std::tuple<double, double, double>>{
             {0.015, 0.015, 0.01}, {0.015, 0.025, 0.01}, {0.025, 0.015, 0.0}}) {
        json coreJson;
        coreJson["functionalDescription"] = json();
        coreJson["name"] = "abt1502 degenerate ring";
        coreJson["functionalDescription"]["type"] = "toroidal";
        coreJson["functionalDescription"]["material"] = "N97";
        coreJson["functionalDescription"]["shape"] = json();
        coreJson["functionalDescription"]["shape"]["family"] = "t";
        coreJson["functionalDescription"]["shape"]["type"] = "custom";
        coreJson["functionalDescription"]["shape"]["name"] = "abt1502 degenerate ring";
        coreJson["functionalDescription"]["shape"]["dimensions"]["A"]["nominal"] = outerDiameter;
        coreJson["functionalDescription"]["shape"]["dimensions"]["B"]["nominal"] = innerDiameter;
        coreJson["functionalDescription"]["shape"]["dimensions"]["C"]["nominal"] = height;
        coreJson["functionalDescription"]["gapping"] = json::array();
        coreJson["functionalDescription"]["numberStacks"] = 1;
        INFO("A=" << outerDiameter << " B=" << innerDiameter << " C=" << height);
        CHECK_THROWS_WITH(Core(coreJson, true), Catch::Matchers::ContainsSubstring("Toroid needs outer diameter"));
    }
}

TEST_CASE("Toroid_Coating_Winding_Window_Offset", "[constructive-model][core][coating][winding-window]") {
    // §5 geometry: a core coating lines the bore, so the usable winding bore
    // shrinks by the coating thickness, while the effective magnetic parameters
    // (computed from the bare ferrite) are unchanged. Uncoated cores are a no-op.
    auto makeToroid = [](const std::string& coating) {
        json coreJson;
        coreJson["functionalDescription"] = json();
        coreJson["name"] = "core_T_40_24_16_coating";
        coreJson["functionalDescription"]["type"] = "toroidal";
        coreJson["functionalDescription"]["material"] = "N97";
        coreJson["functionalDescription"]["shape"] = "T 40/24/16";
        coreJson["functionalDescription"]["gapping"] = json::array();
        coreJson["functionalDescription"]["numberStacks"] = 1;
        if (!coating.empty()) {
            coreJson["functionalDescription"]["coating"] = coating;
        }
        return Core(coreJson, true);
    };

    Core defaulted = makeToroid("");
    Core epoxy = makeToroid("epoxy");
    Core parylene = makeToroid("parylene");

    // A toroid that declares no coating is bare (0): the catalogue states the coating of every
    // part that has one, and no single default stands for an unknown one (real rings range from
    // bare to 0.6 mm). A name-only coating resolves to its datasheet default.
    //
    // ABT #964: this is a FERRITE ring core, and epoxy on ferrite is not the film a powder
    // toroid carries. Fair-Rite's thermo-set plastic adds at most 0.5 mm across a diameter
    // (0.25 mm per surface), Ferroxcube DIMENSIONS its TN jacket at ~0.3 mm, and TDK's coated
    // limits on R 50.0x30.0x20.0 work out to exactly 0.400 mm per surface against the UNCOATED
    // limits, matching the "< 0.4 mm" it states. The old 0.10 mm here was the POWDER-core value,
    // which is still what a powder toroid resolves to.
    REQUIRE(defaulted.get_coating_thickness() == 0.0);
    REQUIRE(defaulted.get_coating_thickness(DimensionalValues::MAXIMUM) == 0.0);
    REQUIRE(defaulted.get_coating_thickness(DimensionalValues::MINIMUM) == 0.0);
    REQUIRE_THAT(epoxy.get_coating_thickness(),
                 Catch::Matchers::WithinAbs(Defaults().defaultFerriteEpoxyCoreCoatingThickness, 1e-12));
    REQUIRE_THAT(parylene.get_coating_thickness(), Catch::Matchers::WithinAbs(12.7e-6, 1e-12));

    // True-uncoated baseline: an explicit zero-thickness coating gives the full bore.
    json uncoatedJson;
    uncoatedJson["functionalDescription"] = json();
    uncoatedJson["name"] = "core_T_40_24_16_uncoated";
    uncoatedJson["functionalDescription"]["type"] = "toroidal";
    uncoatedJson["functionalDescription"]["material"] = "N97";
    uncoatedJson["functionalDescription"]["shape"] = "T 40/24/16";
    uncoatedJson["functionalDescription"]["gapping"] = json::array();
    uncoatedJson["functionalDescription"]["numberStacks"] = 1;
    uncoatedJson["functionalDescription"]["coating"] = {{"type", "epoxy"}, {"thickness", {{"nominal", 0.0}}}};
    Core uncoated(uncoatedJson, true);
    REQUIRE(uncoated.get_coating_thickness() == 0.0);

    double uncoatedRh = uncoated.get_processed_description()->get_winding_windows()[0].get_radial_height().value();
    double epoxyRh = epoxy.get_processed_description()->get_winding_windows()[0].get_radial_height().value();
    double paryleneRh = parylene.get_processed_description()->get_winding_windows()[0].get_radial_height().value();

    // The usable winding bore shrinks by exactly the coating thickness vs the bare bore.
    REQUIRE(epoxyRh < uncoatedRh);
    REQUIRE_THAT(uncoatedRh - epoxyRh,
                 Catch::Matchers::WithinAbs(Defaults().defaultFerriteEpoxyCoreCoatingThickness, 1e-9));
    REQUIRE_THAT(uncoatedRh - paryleneRh, Catch::Matchers::WithinAbs(12.7e-6, 1e-9));
    // Window area follows the reduced radius.
    double epoxyArea = epoxy.get_processed_description()->get_winding_windows()[0].get_area().value();
    REQUIRE_THAT(epoxyArea, Catch::Matchers::WithinRel(std::numbers::pi * epoxyRh * epoxyRh, 1e-9));

    // Effective magnetic parameters are bare-ferrite and must be UNCHANGED by coating.
    auto pb = uncoated.get_processed_description()->get_effective_parameters();
    auto pe = epoxy.get_processed_description()->get_effective_parameters();
    REQUIRE(pb.get_effective_area() == pe.get_effective_area());
    REQUIRE(pb.get_effective_length() == pe.get_effective_length());
    REQUIRE(pb.get_effective_volume() == pe.get_effective_volume());

    // An explicit coating thickness (object form) overrides the name default.
    json explicitJson;
    explicitJson["functionalDescription"] = json();
    explicitJson["name"] = "core_T_40_24_16_explicit_coating";
    explicitJson["functionalDescription"]["type"] = "toroidal";
    explicitJson["functionalDescription"]["material"] = "N97";
    explicitJson["functionalDescription"]["shape"] = "T 40/24/16";
    explicitJson["functionalDescription"]["gapping"] = json::array();
    explicitJson["functionalDescription"]["numberStacks"] = 1;
    explicitJson["functionalDescription"]["coating"] = {{"type", "epoxy"}, {"thickness", {{"nominal", 0.0005}}}};
    Core explicitCore(explicitJson, true);
    REQUIRE_THAT(explicitCore.get_coating_thickness(), Catch::Matchers::WithinAbs(0.0005, 1e-12));
    double explicitRh = explicitCore.get_processed_description()->get_winding_windows()[0].get_radial_height().value();
    REQUIRE_THAT(uncoatedRh - explicitRh, Catch::Matchers::WithinAbs(0.0005, 1e-9));

    // A NON-toroidal core is wound on a bobbin, not directly on the ferrite, so it gets
    // NO default coating even when the coating field is absent.
    json eCoreJson;
    eCoreJson["functionalDescription"] = json();
    eCoreJson["name"] = "core_E_no_coating";
    eCoreJson["functionalDescription"]["type"] = "two-piece set";
    eCoreJson["functionalDescription"]["material"] = "N97";
    eCoreJson["functionalDescription"]["shape"] = "E 42/21/20";
    eCoreJson["functionalDescription"]["gapping"] = json::array();
    eCoreJson["functionalDescription"]["numberStacks"] = 1;
    Core eCore(eCoreJson, true);
    REQUIRE(eCore.get_coating_thickness() == 0.0);

    // A SMALL toroid (OD <= 5.08 mm) is in the parylene size tier (thin film on small bores),
    // which picks its edge radius, but with no coating field it is still bare: 0, and it has
    // no coating dielectric to ask about.
    json smallJson;
    smallJson["functionalDescription"] = json();
    smallJson["name"] = "core_T_small_parylene_default";
    smallJson["functionalDescription"]["type"] = "toroidal";
    smallJson["functionalDescription"]["material"] = "N97";
    smallJson["functionalDescription"]["shape"] = "T 2.5/1.5/1";
    smallJson["functionalDescription"]["gapping"] = json::array();
    smallJson["functionalDescription"]["numberStacks"] = 1;
    Core smallToroid(smallJson, true);
    REQUIRE(smallToroid.get_default_toroid_coating_is_parylene());
    REQUIRE(smallToroid.get_coating_thickness() == 0.0);
    REQUIRE_THROWS(smallToroid.get_coating_relative_permittivity());
}

TEST_CASE("Toroid_Coating_Relative_Permittivity", "[constructive-model][core][coating]") {
    // §7 prerequisite: the coating's relative permittivity is resolved from its
    // insulation material — datasheet default per type, or an explicit material.
    auto makeCore = [](const json& coating) {
        json coreJson;
        coreJson["functionalDescription"] = json();
        coreJson["name"] = "core_coating_permittivity";
        coreJson["functionalDescription"]["type"] = "toroidal";
        coreJson["functionalDescription"]["material"] = "N97";
        coreJson["functionalDescription"]["shape"] = "T 40/24/16";
        coreJson["functionalDescription"]["gapping"] = json::array();
        coreJson["functionalDescription"]["numberStacks"] = 1;
        if (!coating.is_null()) {
            coreJson["functionalDescription"]["coating"] = coating;
        }
        return Core(coreJson, true);
    };

    // Name-only coatings resolve to the datasheet default material permittivity.
    REQUIRE_THAT(makeCore("epoxy").get_coating_relative_permittivity(), Catch::Matchers::WithinAbs(3.6, 1e-9));
    REQUIRE_THAT(makeCore("parylene").get_coating_relative_permittivity(), Catch::Matchers::WithinAbs(3.1, 1e-9));

    // An explicit material overrides the per-type default (Kapton HN = 3.4).
    Core explicitMat = makeCore(json({{"type", "epoxy"}, {"thickness", {{"nominal", 0.0003}}}, {"material", "Kapton HN"}}));
    REQUIRE_THAT(explicitMat.get_coating_relative_permittivity(), Catch::Matchers::WithinAbs(3.4, 1e-9));

    // A toroid with no coating field is bare: it has no coating dielectric, so asking for one
    // throws, exactly as for a bobbin-wound core.
    REQUIRE(makeCore(json(nullptr)).get_coating_thickness() == 0.0);
    REQUIRE_THROWS(makeCore(json(nullptr)).get_coating_relative_permittivity());

    // A NON-toroidal core has no coating, so resolving its permittivity throws rather
    // than inventing one (it is wound on a bobbin, not directly on the ferrite).
    json eCoreJson;
    eCoreJson["functionalDescription"] = json();
    eCoreJson["name"] = "core_E_no_coating_permittivity";
    eCoreJson["functionalDescription"]["type"] = "two-piece set";
    eCoreJson["functionalDescription"]["material"] = "N97";
    eCoreJson["functionalDescription"]["shape"] = "E 42/21/20";
    eCoreJson["functionalDescription"]["gapping"] = json::array();
    eCoreJson["functionalDescription"]["numberStacks"] = 1;
    REQUIRE_THROWS(Core(eCoreJson, true).get_coating_relative_permittivity());
}

}  // namespace

namespace TestDrumCore {
    // ABT #331: drum (open-shape) core geometry. The winding window is the groove between the
    // flanges, the single column is the post with the bore subtracted, and nothing is doubled.
    TEST_CASE("Test_Drum_Core_Geometry", "[core][drum][open-core]") {
        settings.reset();
        clear_databases();
        auto core = OpenMagneticsTesting::get_quick_core("DRH-14X20-4C", json::array(), 1, "Dummy");
        REQUIRE(core.get_functional_description().get_type() == CoreType::OPEN_SHAPE);
        auto processed = core.get_processed_description().value();

        auto windingWindow = processed.get_winding_windows()[0];
        // groove: width (A-C)/2 = (14-9)/2 = 2.5 mm, height E = 12.5 mm
        CHECK_THAT(windingWindow.get_width().value(), Catch::Matchers::WithinRel(0.0025, 1e-6));
        CHECK_THAT(windingWindow.get_height().value(), Catch::Matchers::WithinRel(0.0125, 1e-6));

        auto columns = processed.get_columns();
        REQUIRE(columns.size() == 1);
        // post area pi/4 (C^2 - H^2) = pi/4 (9^2 - 3.2^2) mm^2
        double expectedArea = std::numbers::pi / 4 * (pow(0.009, 2) - pow(0.0032, 2));
        CHECK_THAT(columns[0].get_area(), Catch::Matchers::WithinRel(expectedArea, 0.01));
        // height NOT doubled: single piece
        CHECK_THAT(processed.get_height(), Catch::Matchers::WithinRel(0.020, 1e-6));
        settings.reset();
    }

    // ABT #366: shielded drum (drumRing) — a drum closed by a concentric shield ring,
    // CoreType::PIECE_AND_PLATE. The winding window stays the drum groove, the envelope
    // includes the ring, and process_gap synthesizes the two STRUCTURAL annular clearance
    // gaps ((K - A)/2 each, unrolled-annulus section) instead of the column-based machinery.
    TEST_CASE("Test_Drum_Ring_Core_Geometry", "[core][drum-ring]") {
        settings.reset();
        clear_databases();
        auto core = OpenMagneticsTesting::get_quick_core("DR 2.3 + SRI 3.0", json::array(), 1, "Dummy");
        REQUIRE(core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE);
        auto processed = core.get_processed_description().value();

        // Winding window = drum groove: width (A - C)/2 = (2.3 - 1.1)/2 mm, height E = 0.58 mm.
        auto windingWindow = processed.get_winding_windows()[0];
        CHECK_THAT(windingWindow.get_width().value(), Catch::Matchers::WithinRel((0.0023 - 0.0011) / 2, 1e-6));
        CHECK_THAT(windingWindow.get_height().value(), Catch::Matchers::WithinRel(0.00058, 1e-6));

        // Envelope includes the ring: width/depth = ring OD J, height = max(B, L).
        CHECK_THAT(processed.get_width(), Catch::Matchers::WithinRel(0.003, 1e-6));
        CHECK_THAT(processed.get_height(), Catch::Matchers::WithinRel(0.00105, 1e-6));

        // Two structural annular gaps: residual, length (K - A)/2 = 50 um, area = mean
        // cylindrical surface over each flange thickness, mirrored about the equator.
        auto gapping = core.get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 2);
        double meanRadius = (0.0023 + 0.0024) / 4;
        for (auto& gap : gapping) {
            CHECK(gap.get_type() == GapType::RESIDUAL);
            CHECK_THAT(gap.get_length(), Catch::Matchers::WithinRel((0.0024 - 0.0023) / 2, 1e-4));
            CHECK_THAT(gap.get_area().value(),
                       Catch::Matchers::WithinRel(2 * std::numbers::pi * meanRadius * 0.00021, 0.01));
        }
        CHECK_THAT(gapping[0].get_coordinates().value()[1],
                   Catch::Matchers::WithinAbs((0.001 - 0.00021) / 2, 1e-6));
        CHECK_THAT(gapping[1].get_coordinates().value()[1],
                   Catch::Matchers::WithinAbs(-(0.001 - 0.00021) / 2, 1e-6));

        // The geometrical description is drum solid (CLOSED) + ring closer (PLATE).
        auto geometricalDescription = core.create_geometrical_description().value();
        REQUIRE(geometricalDescription.size() == 2);
        CHECK(geometricalDescription[0].get_type() == CoreGeometricalDescriptionElementType::CLOSED);
        CHECK(geometricalDescription[1].get_type() == CoreGeometricalDescriptionElementType::PLATE);

        // User gapping on a drumRing is rejected: nothing can be ground on the assembly.
        auto userGapping = json::array();
        userGapping.push_back(json{{"type", "subtractive"}, {"length", 0.0001}});
        CHECK_THROWS(OpenMagneticsTesting::get_quick_core("DR 2.3 + SRI 3.0", userGapping, 1, "Dummy"));
        settings.reset();
    }

    // ABT #357: molded composite body (WE-MAPI class) — a single pressed CLOSED solid whose
    // distributed gap lives in the material. Magnetically a pot core with a rectangular outer
    // boundary: post + two plates + return shell. MAPI-4020-like custom dimensions (vendors
    // publish no internals; the cavity here is a plausible reconstruction for geometry tests).
    // Letters per the pot-core convention: D cavity height, E cavity OD, F post diameter.
    TEST_CASE("Test_Molded_Core_Geometry", "[core][molded]") {
        settings.reset();
        clear_databases();
        json shapeJson = {
            {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "molded"},
            {"aliases", json::array()}, {"name", "MAPI-like 4020"},
            {"dimensions", {
                {"A", {{"nominal", 0.0041}}}, {"B", {{"nominal", 0.0021}}}, {"C", {{"nominal", 0.0041}}},
                {"D", {{"nominal", 0.0014}}}, {"E", {{"nominal", 0.0030}}}, {"F", {{"nominal", 0.0012}}}}}
        };
        json coreJson;
        coreJson["functionalDescription"] = {
            {"type", "closedShape"}, {"material", "Kool Mµ 26"}, {"shape", shapeJson},
            {"gapping", json::array()}, {"numberStacks", 1}};
        Core core(coreJson);
        core.process_data();
        core.process_gap();
        REQUIRE(core.get_functional_description().get_type() == CoreType::CLOSED_SHAPE);
        auto processed = core.get_processed_description().value();

        // Winding window = the coil cavity annulus (pot-core letter convention):
        // width (E - F)/2, height D.
        auto windingWindow = processed.get_winding_windows()[0];
        CHECK_THAT(windingWindow.get_width().value(), Catch::Matchers::WithinRel((0.0030 - 0.0012) / 2, 1e-6));
        CHECK_THAT(windingWindow.get_height().value(), Catch::Matchers::WithinRel(0.0014, 1e-6));

        // Central post + return-shell columns.
        auto columns = processed.get_columns();
        REQUIRE(columns.size() == 2);
        CHECK_THAT(columns[0].get_area(),
                   Catch::Matchers::WithinRel(std::numbers::pi / 4 * pow(0.0012, 2), 0.01));
        double expectedShellArea = 0.0041 * 0.0041 - std::numbers::pi / 4 * pow(0.0030, 2);
        CHECK_THAT(columns[1].get_area(), Catch::Matchers::WithinRel(expectedShellArea, 0.01));

        // Body envelope, nothing doubled.
        CHECK_THAT(processed.get_width(), Catch::Matchers::WithinRel(0.0041, 1e-6));
        CHECK_THAT(processed.get_height(), Catch::Matchers::WithinRel(0.0021, 1e-6));

        // No gaps, ever: neither synthesized residual gaps nor user gapping.
        CHECK(core.get_functional_description().get_gapping().empty());
        auto effectiveParameters = processed.get_effective_parameters();
        double bodyVolume = 0.0041 * 0.0041 * 0.0021;
        CHECK(effectiveParameters.get_effective_volume() > 0);
        CHECK(effectiveParameters.get_effective_volume() < bodyVolume);
        // The path length must exceed one cavity-height-plus-radial loop and stay below a few
        // body perimeters — a gross sectioning error would leave this band.
        CHECK(effectiveParameters.get_effective_length() > 0.0021);
        CHECK(effectiveParameters.get_effective_length() < 4 * (0.0041 + 0.0021));

        // Single CLOSED solid in the geometrical description.
        auto geometricalDescription = core.create_geometrical_description().value();
        REQUIRE(geometricalDescription.size() == 1);
        CHECK(geometricalDescription[0].get_type() == CoreGeometricalDescriptionElementType::CLOSED);

        // Discrete gapping is physically meaningless on a molded body. The Core(json)
        // constructor already processes, so the throw fires during construction.
        json gappedCoreJson = coreJson;
        gappedCoreJson["functionalDescription"]["gapping"].push_back(
            json{{"type", "subtractive"}, {"length", 0.0001}});
        CHECK_THROWS(Core(gappedCoreJson).process_gap());
        settings.reset();
    }

    // ABT #362: semi-shielded drum — a wound drum overcoated with magnetic epoxy acting as a
    // low-mu return shell (WE-LQS class). Letters: drum A..H + shell envelope J/K/L. The shell
    // is cast in contact (no gaps); its material rides the magneticEpoxy coating.
    TEST_CASE("Test_Drum_Semishielded_Core_Geometry", "[core][drum-semishielded]") {
        settings.reset();
        clear_databases();
        json shapeJson = {
            {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "drumSemishielded"},
            {"aliases", json::array()}, {"name", "LQS-like 4018"},
            {"dimensions", {
                {"A", {{"nominal", 0.0038}}}, {"B", {{"nominal", 0.0018}}}, {"C", {{"nominal", 0.0015}}},
                {"D", {{"nominal", 0.0004}}}, {"E", {{"nominal", 0.0010}}}, {"F", {{"nominal", 0.0004}}},
                {"J", {{"nominal", 0.0040}}}, {"K", {{"nominal", 0.0040}}}, {"L", {{"nominal", 0.0018}}}}}
        };
        json coreJson;
        coreJson["functionalDescription"] = {
            {"type", "pieceAndPlate"}, {"material", "3C90"}, {"shape", shapeJson},
            {"gapping", json::array()}, {"numberStacks", 1},
            {"coating", {{"type", "magneticEpoxy"}, {"thickness", {{"nominal", 0.0001}}}, {"material", "Kool Mµ 26"}}}};
        Core core(coreJson);
        core.process_data();
        core.process_gap();
        REQUIRE(core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE);
        auto processed = core.get_processed_description().value();

        // Winding window stays the drum groove: width (A - C)/2, height E.
        auto windingWindow = processed.get_winding_windows()[0];
        CHECK_THAT(windingWindow.get_width().value(), Catch::Matchers::WithinRel((0.0038 - 0.0015) / 2, 1e-6));
        CHECK_THAT(windingWindow.get_height().value(), Catch::Matchers::WithinRel(0.0010, 1e-6));

        // Envelope = the finished body J x K x L.
        CHECK_THAT(processed.get_width(), Catch::Matchers::WithinRel(0.0040, 1e-6));
        CHECK_THAT(processed.get_height(), Catch::Matchers::WithinRel(0.0018, 1e-6));

        // No gaps ever: the glue is cast in contact.
        CHECK(core.get_functional_description().get_gapping().empty());
        auto effectiveParameters = processed.get_effective_parameters();
        CHECK(effectiveParameters.get_effective_length() > 0.0018);
        CHECK(effectiveParameters.get_effective_length() < 4 * (0.0040 + 0.0018));

        // Drum solid (CLOSED) + glue shell closer (PLATE).
        auto geometricalDescription = core.create_geometrical_description().value();
        REQUIRE(geometricalDescription.size() == 2);
        CHECK(geometricalDescription[0].get_type() == CoreGeometricalDescriptionElementType::CLOSED);
        CHECK(geometricalDescription[1].get_type() == CoreGeometricalDescriptionElementType::PLATE);

        // User gapping rejected.
        json gappedCoreJson = coreJson;
        gappedCoreJson["functionalDescription"]["gapping"].push_back(
            json{{"type", "subtractive"}, {"length", 0.0001}});
        CHECK_THROWS(Core(gappedCoreJson).process_gap());

        // A shell envelope smaller than the drum is impossible (letters describe the FINISHED body).
        json badShapeCoreJson = coreJson;
        badShapeCoreJson["functionalDescription"]["shape"]["dimensions"]["J"] = {{"nominal", 0.0030}};
        CHECK_THROWS(Core(badShapeCoreJson).process_data());
        settings.reset();
    }

    // ABT #2414: Ae = c1/c2 is a length-weighted harmonic mean of the areas along the path, so with
    // consistent integrals it can never fall below the smallest of them. The drum flange c2 term was
    // copied from the pot core, which halves both c1 and c2 afterwards; the drum code halved only c1,
    // so c2 was doubled and Ae/Le came out 1-48 % low, below minimumArea on 83 catalogue shapes.
    TEST_CASE("Test_Drum_Family_Effective_Area_Is_Not_Below_Minimum_Area", "[core][drum][drum-ring][drum-semishielded]" "[smoke-test]") {
        settings.reset();
        clear_databases();
        size_t checked = 0;
        std::vector<std::string> belowMinimum;
        for (auto family : {CoreShapeFamily::DRUM, CoreShapeFamily::DRUM_RING, CoreShapeFamily::DRUM_SEMISHIELDED}) {
            for (auto& name : get_core_shape_names(family)) {
                auto shape = find_core_shape_by_name(name);
                json shapeJson;
                to_json(shapeJson, shape);
                json coreJson;
                coreJson["functionalDescription"] = {
                    {"material", "3C95"}, {"shape", shapeJson},
                    {"gapping", json::array()}, {"numberStacks", 1}};
                coreJson["functionalDescription"]["type"] = json(core_type_for_shape_family(family));
                Core core(coreJson);
                auto effectiveParameters = core.get_processed_description()->get_effective_parameters();
                checked++;
                if (effectiveParameters.get_effective_area() < effectiveParameters.get_minimum_area() * (1 - 1e-9)) {
                    belowMinimum.push_back(name + " (Ae " + std::to_string(effectiveParameters.get_effective_area() * 1e6) +
                                           " mm2 < Amin " + std::to_string(effectiveParameters.get_minimum_area() * 1e6) + " mm2)");
                }
            }
        }
        REQUIRE(checked > 200);
        INFO("drum-family shapes with Ae below minimumArea: " << [&] {
            std::string joined;
            for (auto& entry : belowMinimum) {
                joined += "\n  " + entry;
            }
            return joined;
        }());
        CHECK(belowMinimum.empty());
        settings.reset();
    }

    // ABT #2410: a design edited from a two-piece set (PQ 27/15 here) to a semi-shielded drum carries the
    // previous core's processed gapping: its RESIDUAL mating-plane gaps. They are not the user's, so the drum
    // drops and re-derives them (a cast shell has none) instead of refusing the whole core, as drumRing does.
    // A user gap next to them is still refused.
    TEST_CASE("Test_Drum_Semishielded_Drops_Carried_Residual_Gaps", "[core][drum-semishielded]") {
        settings.reset();
        clear_databases();
        auto previousCore = OpenMagneticsTesting::get_quick_core("PQ 27/15", OpenMagneticsTesting::get_residual_gap(), 1, "3C90");
        json carriedGapping = json::array();
        for (auto& gap : previousCore.get_functional_description().get_gapping()) {
            json gapJson;
            to_json(gapJson, gap);
            carriedGapping.push_back(gapJson);
        }
        REQUIRE(carriedGapping.size() > 0);
        for (auto& gapJson : carriedGapping) {
            REQUIRE(gapJson["type"] == "residual");
        }

        json shapeJson = {
            {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "drumSemishielded"},
            {"aliases", json::array()}, {"name", "LQS-like 4018"},
            {"dimensions", {
                {"A", {{"nominal", 0.0038}}}, {"B", {{"nominal", 0.0018}}}, {"C", {{"nominal", 0.0015}}},
                {"D", {{"nominal", 0.0004}}}, {"E", {{"nominal", 0.0010}}}, {"F", {{"nominal", 0.0004}}},
                {"J", {{"nominal", 0.0040}}}, {"K", {{"nominal", 0.0040}}}, {"L", {{"nominal", 0.0018}}}}}
        };
        json coreJson;
        coreJson["functionalDescription"] = {
            {"type", "pieceAndPlate"}, {"material", "3C90"}, {"shape", shapeJson},
            {"gapping", json::array()}, {"numberStacks", 1},
            {"coating", {{"type", "magneticEpoxy"}, {"thickness", {{"nominal", 0.0001}}}, {"material", "Kool Mµ 26"}}}};
        Core cleanCore(coreJson);
        auto cleanEffectiveLength = cleanCore.get_processed_description()->get_effective_parameters().get_effective_length();

        json carriedCoreJson = coreJson;
        carriedCoreJson["functionalDescription"]["gapping"] = carriedGapping;
        Core carriedCore(carriedCoreJson);
        carriedCore.process_gap();
        CHECK(carriedCore.get_functional_description().get_gapping().empty());
        CHECK_THAT(carriedCore.get_processed_description()->get_effective_parameters().get_effective_length(),
                   Catch::Matchers::WithinRel(cleanEffectiveLength, 1e-9));

        // A user gap beside the carried residuals is still refused.
        json userGappedCoreJson = carriedCoreJson;
        userGappedCoreJson["functionalDescription"]["gapping"].push_back(
            json{{"type", "subtractive"}, {"length", 0.0001}});
        CHECK_THROWS_WITH(Core(userGappedCoreJson).process_gap(),
                          Catch::Matchers::ContainsSubstring("Semi-shielded drums cannot be gapped"));
        json additiveCoreJson = coreJson;
        additiveCoreJson["functionalDescription"]["gapping"] = json::array({json{{"type", "additive"}, {"length", 0.0001}}});
        CHECK_THROWS_WITH(Core(additiveCoreJson).process_gap(),
                          Catch::Matchers::ContainsSubstring("Semi-shielded drums cannot be gapped"));
        settings.reset();
    }

    // ABT #366/#362/#357: the 2D painter used to reconstruct a mirrored half-set for EVERY
    // non-toroidal family, drawing drums/drumRings/semi-shielded/molded as nonsense; they now
    // route to paint_drum_family_core. Smoke: each family paints a valid, non-empty SVG.
    TEST_CASE("Test_Drum_Family_Core_Painter_Smoke", "[core][drum][drum-ring][drum-semishielded][molded][painter]" "[smoke-test]") {
        settings.reset();
        clear_databases();
        auto outputFilePath = std::filesystem::path{std::source_location::current().file_name()}
                                  .parent_path().append("..").append("output");
        std::filesystem::create_directories(outputFilePath);

        json semishieldedShape = {
            {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "drumSemishielded"},
            {"aliases", json::array()}, {"name", "LQS-like 4018"},
            {"dimensions", {
                {"A", {{"nominal", 0.0038}}}, {"B", {{"nominal", 0.0018}}}, {"C", {{"nominal", 0.0015}}},
                {"D", {{"nominal", 0.0004}}}, {"E", {{"nominal", 0.0010}}}, {"F", {{"nominal", 0.0004}}},
                {"J", {{"nominal", 0.0040}}}, {"K", {{"nominal", 0.0040}}}, {"L", {{"nominal", 0.0018}}}}}
        };
        json moldedShape = {
            {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "molded"},
            {"aliases", json::array()}, {"name", "MAPI-like 4020"},
            {"dimensions", {
                {"A", {{"nominal", 0.0041}}}, {"B", {{"nominal", 0.0021}}}, {"C", {{"nominal", 0.0041}}},
                {"D", {{"nominal", 0.0014}}}, {"E", {{"nominal", 0.0030}}}, {"F", {{"nominal", 0.0012}}}}}
        };

        std::vector<std::pair<std::string, Core>> cores;
        cores.emplace_back("drum", OpenMagneticsTesting::get_quick_core("DRH-14X20-4C", json::array(), 1, "Dummy"));
        cores.emplace_back("drum_ring", OpenMagneticsTesting::get_quick_core("DR 2.3 + SRI 3.0", json::array(), 1, "Dummy"));
        for (auto& [label, shapeJson] : std::vector<std::pair<std::string, json>>{
                 {"drum_semishielded", semishieldedShape}, {"molded", moldedShape}}) {
            json coreJson;
            coreJson["functionalDescription"] = {
                {"type", label == "molded" ? "closedShape" : "pieceAndPlate"}, {"material", "Dummy"},
                {"shape", shapeJson}, {"gapping", json::array()}, {"numberStacks", 1}};
            Core core(coreJson);
            core.process_data();
            cores.emplace_back(label, core);
        }

        json coilJson;
        coilJson["bobbin"] = "Dummy";
        coilJson["functionalDescription"] = json::array();
        coilJson["functionalDescription"].push_back(json{
            {"name", "winding 0"}, {"numberTurns", 1}, {"numberParallels", 1},
            {"isolationSide", "primary"}, {"wire", "Dummy"}});

        for (auto& [label, core] : cores) {
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
            auto outFile = outputFilePath;
            outFile.append("Test_Painter_" + label + ".svg");
            std::filesystem::remove(outFile);
            OpenMagnetics::Painter painter(outFile);
            painter.paint_core(magnetic);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
        settings.reset();
    }
}

// ABT #366/#362/#357: SATURATION CURRENT for the new families. Isat is a headline datasheet
// spec for every one of them (drum, shielded drum, semi-shielded, molded), and it runs through
// a different chain than inductance — Bsat(T) x N x Ae / L — where L itself comes from the
// family's own model (open-core demagnetising for a bare drum, mixed-material sectioning for a
// semi-shielded, closed-circuit for drumRing/molded). None of that was exercised, so this pins
// that the chain runs and orders physically: for one turn count, MORE inductance means LESS
// saturation current, so the shielded assembly must saturate EARLIER than the bare drum it is
// built from.
namespace TestNewFamilySaturation {
    TEST_CASE("Test_Drum_Family_Saturation_Current", "[core][drum][drum-ring][molded][saturation]") {
        settings.reset();
        clear_databases();
        int64_t numberTurns = 20;

        json coilJson;
        coilJson["bobbin"] = "Dummy";
        coilJson["functionalDescription"] = json::array({{
            {"name", "winding 0"}, {"numberTurns", numberTurns}, {"numberParallels", 1},
            {"isolationSide", "primary"}, {"wire", "Dummy"}}});

        auto magneticFromCore = [&](const Core& core) {
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(OpenMagnetics::Coil(coilJson));
            return magnetic;
        };

        // Bare drum with the same drum dimensions as the shielded pair below.
        json bareShape = {
            {"magneticCircuit", "open"}, {"type", "custom"}, {"family", "drum"},
            {"aliases", json::array()}, {"name", "DR 2.3 bare"},
            {"dimensions", {
                {"A", {{"nominal", 0.0023}}}, {"B", {{"nominal", 0.001}}}, {"C", {{"nominal", 0.0011}}},
                {"D", {{"nominal", 0.00021}}}, {"E", {{"nominal", 0.00058}}}, {"F", {{"nominal", 0.00021}}}}}
        };
        json bareCoreJson;
        bareCoreJson["functionalDescription"] = {
            {"type", "openShape"}, {"material", "3C90"}, {"shape", bareShape},
            {"gapping", json::array()}, {"numberStacks", 1}};
        Core bareDrum(bareCoreJson);
        bareDrum.process_data();
        auto bareMagnetic = magneticFromCore(bareDrum);
        double bareSaturationCurrent = bareMagnetic.calculate_saturation_current(25);

        // Shielded drum: same drum, closed by its ring.
        auto shieldedCore = OpenMagneticsTesting::get_quick_core("DR 2.3 + SRI 3.0", json::array(), 1, "3C90");
        auto shieldedMagnetic = magneticFromCore(shieldedCore);
        double shieldedSaturationCurrent = shieldedMagnetic.calculate_saturation_current(25);

        // Molded composite body.
        json moldedShape = {
            {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "molded"},
            {"aliases", json::array()}, {"name", "MAPI-like 4020"},
            {"dimensions", {
                {"A", {{"nominal", 0.0041}}}, {"B", {{"nominal", 0.0021}}}, {"C", {{"nominal", 0.0041}}},
                {"D", {{"nominal", 0.0014}}}, {"E", {{"nominal", 0.0030}}}, {"F", {{"nominal", 0.0012}}}}}
        };
        json moldedCoreJson;
        moldedCoreJson["functionalDescription"] = {
            {"type", "closedShape"}, {"material", "Kool Mµ 26"}, {"shape", moldedShape},
            {"gapping", json::array()}, {"numberStacks", 1}};
        Core moldedCore(moldedCoreJson);
        moldedCore.process_data();
        moldedCore.process_gap();
        auto moldedMagnetic = magneticFromCore(moldedCore);
        double moldedSaturationCurrent = moldedMagnetic.calculate_saturation_current(25);

        // Semi-shielded: same drum, closed by a magnetic-epoxy shell (its permeability comes
        // from the magneticEpoxy coating, so this also proves the mixed-material inductance path
        // feeds the saturation chain).
        json semishieldedShape = {
            {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "drumSemishielded"},
            {"aliases", json::array()}, {"name", "LQS-like 4018"},
            {"dimensions", {
                {"A", {{"nominal", 0.0038}}}, {"B", {{"nominal", 0.0018}}}, {"C", {{"nominal", 0.0015}}},
                {"D", {{"nominal", 0.0004}}}, {"E", {{"nominal", 0.0010}}}, {"F", {{"nominal", 0.0004}}},
                {"J", {{"nominal", 0.0040}}}, {"K", {{"nominal", 0.0040}}}, {"L", {{"nominal", 0.0018}}}}}
        };
        json semishieldedCoreJson;
        semishieldedCoreJson["functionalDescription"] = {
            {"type", "pieceAndPlate"}, {"material", "3C90"}, {"shape", semishieldedShape},
            {"gapping", json::array()}, {"numberStacks", 1},
            {"coating", {{"type", "magneticEpoxy"}, {"thickness", {{"nominal", 0.0001}}}, {"material", "Kool Mµ 26"}}}};
        Core semishieldedCore(semishieldedCoreJson);
        semishieldedCore.process_data();
        semishieldedCore.process_gap();
        auto semishieldedMagnetic = magneticFromCore(semishieldedCore);
        double semishieldedSaturationCurrent = semishieldedMagnetic.calculate_saturation_current(25);

        UNSCOPED_INFO("Isat @20T: bare drum " << bareSaturationCurrent << " A, shielded "
                      << shieldedSaturationCurrent << " A, semi-shielded "
                      << semishieldedSaturationCurrent << " A, molded " << moldedSaturationCurrent << " A");
        for (double saturationCurrent : {bareSaturationCurrent, shieldedSaturationCurrent,
                                         semishieldedSaturationCurrent, moldedSaturationCurrent}) {
            CHECK(std::isfinite(saturationCurrent));
            CHECK(saturationCurrent > 0);
        }
        // The ferrite ring multiplies inductance (~2.9x on this pair), so with the same turns the
        // shielded assembly reaches Bsat at a proportionally lower current than the bare drum.
        CHECK(shieldedSaturationCurrent < bareSaturationCurrent);
        settings.reset();
    }
}

// ABT #379: a caller that DECLARES a multicolumn core (one winding window per column) must keep
// that topology through processing. It used to be silently reduced to the single window the E
// family rebuilds from its functionalDescription, and the failure then surfaced far away and
// blamed the wrong object: the coil's section-derived placement resolved "window 2",
// ReluctanceNetwork found one window, and the error named the WINDING
// ("Winding Secondary references winding window 2 but the core has 1 winding windows") for
// something the CORE processing had dropped. Fixture mirrors OMFEM's multicolumn E42.
namespace TestMulticolumnWindows {
    TEST_CASE("Test_Core_Declared_Multicolumn_Windows_Survive_Processing", "[core][multicolumn]") {
        settings.reset();
        clear_databases();

        auto declaredCore = OpenMagneticsTesting::get_quick_core("E 42/21/20", json::array(), 1, "3C97");
        settings.set_core_per_column_winding_windows(true);
        auto multicolumnCore = OpenMagneticsTesting::get_quick_core("E 42/21/20", json::array(), 1, "3C97");
        auto declaredWindows = multicolumnCore.get_processed_description().value().get_winding_windows();
        settings.reset();
        REQUIRE(declaredWindows.size() > 1);  // the per-column machinery produced the topology

        // Hand that multi-window description to a core built the ordinary (single-window) way,
        // exactly as a caller supplying a multicolumn MAS file does, then re-process.
        auto processedDescription = declaredCore.get_processed_description().value();
        processedDescription.set_winding_windows(declaredWindows);
        declaredCore.set_processed_description(processedDescription);
        REQUIRE(declaredCore.get_processed_description().value().get_winding_windows().size() == declaredWindows.size());

        declaredCore.process_data();

        auto survivingWindows = declaredCore.get_processed_description().value().get_winding_windows();
        UNSCOPED_INFO("declared " << declaredWindows.size() << " winding windows, kept "
                      << survivingWindows.size() << " after processing");
        CHECK(survivingWindows.size() == declaredWindows.size());
        // Each window still names the column it wraps, which is what winding placement resolves.
        for (auto& windingWindow : survivingWindows) {
            CHECK(windingWindow.get_column().has_value());
        }
        settings.reset();
    }

    // The end-to-end shape of ABT #379, with the MAS file that reported it: a hand-authored
    // 3-column E 42 transformer whose windings carry no explicit windingWindow (placement lives
    // on the sections). Before the fix, re-processing collapsed 3 windows to 1, the coil's
    // section-derived window 2 then fell outside the core, and the thrown message blamed the
    // winding. Now the declared topology survives and the magnetic simulates.
    TEST_CASE("Test_Core_Multicolumn_Mas_File_Simulates", "[core][multicolumn]" "[smoke-test]") {
        settings.reset();
        auto path = std::filesystem::path{std::source_location::current().file_name()}
                        .parent_path().append("testData").append("multicolumn_e42_transformer.json");
        std::ifstream masFile(path);
        REQUIRE(masFile.good());
        json masJson = json::parse(masFile);

        OpenMagnetics::Magnetic magnetic(masJson["magnetic"]);
        auto processedWindows = magnetic.get_core().get_processed_description().value().get_winding_windows();
        UNSCOPED_INFO("core kept " << processedWindows.size() << " winding windows after construction");
        CHECK(processedWindows.size() == 3);

        // The path that used to throw with the misleading message.
        OpenMagnetics::Inputs inputs(masJson["inputs"]);
        OpenMagnetics::MagneticSimulator simulator;
        OpenMagnetics::Mas simulated;
        REQUIRE_NOTHROW(simulated = simulator.simulate(inputs, magnetic));
        REQUIRE(simulated.get_outputs().size() > 0);

        // ABT #925: this fixture shipped with designRequirements.turnsRatios = 1e9 for a 24:12
        // coil, so its generated secondary excitation carried 1e9 A. Nothing noticed until
        // simulate() grew a thermal step (ABT #906): 1.26e16 W of ohmic loss in the secondary
        // drove the thermal network to 5.7e6 K and it refused to converge, and the throw read as
        // a thermal-solver bug rather than as impossible input. Pin the ampere-turn balance so a
        // regenerated fixture cannot go unphysical again without saying so here.
        auto primaryExcitation = inputs.get_winding_excitation(0, 0);
        auto secondaryExcitation = inputs.get_winding_excitation(0, 1);
        double primaryAmpereTurns = primaryExcitation.get_current()->get_processed()->get_rms().value()
                                    * magnetic.get_coil().get_functional_description()[0].get_number_turns();
        double secondaryAmpereTurns = secondaryExcitation.get_current()->get_processed()->get_rms().value()
                                      * magnetic.get_coil().get_functional_description()[1].get_number_turns();
        UNSCOPED_INFO("primary " << primaryAmpereTurns << " At, secondary " << secondaryAmpereTurns << " At");
        CHECK_THAT(secondaryAmpereTurns, Catch::Matchers::WithinRel(primaryAmpereTurns, 0.01));
        auto& output = simulated.get_outputs()[0];
        REQUIRE(output.get_inductance());
        double inductance = OpenMagnetics::resolve_dimensional_values(
            output.get_inductance()->get_magnetizing_inductance().get_magnetizing_inductance());
        UNSCOPED_INFO("magnetizing inductance " << inductance * 1e6 << " uH");
        CHECK(std::isfinite(inductance));
        CHECK(inductance > 0);

        // Preserving the windows is only half the point: the network must actually USE them.
        // The primary sits on a LATERAL column, so its driving-point reluctance is
        // R_lateral + (R_central || R_other_lateral) -- strictly worse than the central-column
        // path the lumped N^2/R model assumes. Pin that the placed answer is the lower one, so a
        // future regression that silently reverts to the ideal single-window circuit is caught
        // even though nothing throws.
        // Preserving the windows is only half the point: the placement must actually REACH the
        // physics. The two windings sit on DIFFERENT legs of the E core, so they must resolve to
        // different columns -- with the collapsed single window this resolution is exactly what
        // threw. Their coupling is then the real flux divider (secondary flux splits between the
        // centre leg and the far leg), not the ideal rank-1 coupling a one-window core implies.
        REQUIRE(OpenMagnetics::ReluctanceNetwork::has_non_main_placement(magnetic));
        auto columnIndexPerWinding = OpenMagnetics::ReluctanceNetwork::resolve_winding_column_indexes(magnetic);
        REQUIRE(columnIndexPerWinding.size() == 2);
        UNSCOPED_INFO("Primary on column " << columnIndexPerWinding[0] << ", Secondary on column "
                      << columnIndexPerWinding[1]);
        CHECK(columnIndexPerWinding[0] != columnIndexPerWinding[1]);

        OpenMagnetics::Inductance inductanceModel;
        auto inductanceMatrix = inductanceModel.calculate_inductance_matrix(magnetic, 100000).get_magnitude();
        double selfPrimary = inductanceMatrix["Primary"]["Primary"].get_nominal().value();
        double selfSecondary = inductanceMatrix["Secondary"]["Secondary"].get_nominal().value();
        double mutual = inductanceMatrix["Primary"]["Secondary"].get_nominal().value();
        double couplingCoefficient = std::abs(mutual) / std::sqrt(selfPrimary * selfSecondary);
        UNSCOPED_INFO("coupling coefficient " << couplingCoefficient);
        CHECK(couplingCoefficient > 0.1);
        CHECK(couplingCoefficient < 0.999);
        settings.reset();
    }
}

// A CATALOGUE record whose gapping cannot fit its columns must be refused at load, naming itself.
// process_gap() reports that by returning false, which is a NORMAL answer during core advising —
// the CoreAdviser sweeps candidate gap lengths and necessarily generates some that do not fit,
// then skips them — but never legitimate for a shipped part. Left unchecked such a record carried
// gaps with no area and killed the first consumer that swept the whole catalogue, with a bare
// "[GAP_INVALID_DIMENSIONS] Gap Area is not set" naming neither the core nor the reason. Finding
// the culprits took a full-catalogue scan: seven Magnetics parts whose gap lengths were exact mil
// values stored 1000x too large, e.g. a 127 mm gap on a 19.3 mm core (5 mil, i.e. 0.127 mm). Data
// fixed in MAS; this keeps the next such record from getting in quietly.
TEST_CASE("Test_Catalogue_Core_With_Impossible_Gapping_Is_Refused_By_Name", "[core][gapping]") {
    settings.reset();
    clear_databases();

    // One record, shaped exactly like the catalogue bug: 127 mm of gap in a 19.3 mm core.
    json impossibleRecord;
    impossibleRecord["name"] = "E 19.3/4.8 - 3C97 - Gapped 127.000 mm";
    impossibleRecord["functionalDescription"] = json();
    impossibleRecord["functionalDescription"]["type"] = "twoPieceSet";
    impossibleRecord["functionalDescription"]["material"] = "3C97";
    impossibleRecord["functionalDescription"]["shape"] = "E 19.3/4.8";
    impossibleRecord["functionalDescription"]["numberStacks"] = 1;
    impossibleRecord["functionalDescription"]["gapping"] = json::array({
        {{"type", "subtractive"}, {"length", 0.127}},
        {{"type", "residual"}, {"length", 0.000005}},
        {{"type", "residual"}, {"length", 0.000005}},
    });

    std::string message;
    try {
        load_cores(impossibleRecord.dump());
        message = "no exception";
    }
    catch (const std::exception& exception) {
        message = exception.what();
    }
    UNSCOPED_INFO(message);
    CHECK(message.find("E 19.3/4.8 - 3C97 - Gapped 127.000 mm") != std::string::npos);  // names itself
    CHECK(message.find("does not fit its columns") != std::string::npos);

    // The same record with the gap it was meant to have loads, and its gaps carry an area.
    clear_databases();
    impossibleRecord["name"] = "E 19.3/4.8 - 3C97 - Gapped 0.127 mm";
    impossibleRecord["functionalDescription"]["gapping"][0]["length"] = 0.000127;
    REQUIRE_NOTHROW(load_cores(impossibleRecord.dump()));
    REQUIRE(OpenMagnetics::coreDatabase.size() == 1);
    for (auto& gap : OpenMagnetics::coreDatabase[0].get_functional_description().get_gapping()) {
        CHECK(gap.get_area().has_value());
    }
    clear_databases();
    settings.reset();
}

// ABT #680: calculate_core_gapping() and every other caller that hands process_gap() one
// specific core it expects to already be valid must not get back a schema-invalid gap (every
// derived field null) when the gap is too long for its column -- it must throw right where the
// mismatch is known. process_gap() itself must keep returning bare false: CoreAdviser sweeps
// candidate gap lengths and depends on that bool to silently skip the ones that don't fit
// (see the comment on the Core(json) constructor). process_gap_or_throw() is the loud variant.
TEST_CASE("ABT680_Gap_Longer_Than_Column_Opening_Throws_Instead_Of_Returning_Null_Fields", "[core][gapping]" "[smoke-test]") {
    // Same custom E+I geometry as the bug report, typed as the piece-and-plate set its EI family is
    // (ABT #2372): the column opening is the E's own leg length D, so the threshold is D, not the
    // 2*D the report measured on the mirrored E+E it was then processed as.
    auto coreJson = [](double gapLength) {
        json j;
        j["name"] = "t";
        j["functionalDescription"]["type"] = "pieceAndPlate";
        j["functionalDescription"]["material"] = "3C95";
        j["functionalDescription"]["shape"]["type"] = "custom";
        j["functionalDescription"]["shape"]["family"] = "ei";
        j["functionalDescription"]["shape"]["name"] = "t";
        j["functionalDescription"]["shape"]["dimensions"]["A"] = 0.0182;
        j["functionalDescription"]["shape"]["dimensions"]["B"] = 0.00745;
        j["functionalDescription"]["shape"]["dimensions"]["C"] = 0.0182;
        j["functionalDescription"]["shape"]["dimensions"]["D"] = 0.00047;
        j["functionalDescription"]["shape"]["dimensions"]["E"] = 0.01018;
        j["functionalDescription"]["shape"]["dimensions"]["F"] = 0.0014;
        j["functionalDescription"]["shape"]["dimensions"]["B2"] = 0.0014;
        j["functionalDescription"]["gapping"] = json::array({{{"type", "subtractive"}, {"length", gapLength}}});
        j["functionalDescription"]["numberStacks"] = 1;
        return j;
    };

    SECTION("just inside the threshold: process_gap() succeeds and every field is populated") {
        Core core(coreJson(0.00047), false, false, false);
        core.process_data();
        REQUIRE(core.process_gap());
        auto gapping = core.get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 3u);
        CHECK(gapping[0].get_coordinates().has_value());
        CHECK(gapping[0].get_area().has_value());
    }

    SECTION("just past the threshold: process_gap() still just returns false") {
        Core core(coreJson(0.00048), false, false, false);
        core.process_data();
        CHECK_FALSE(core.process_gap());
    }

    SECTION("just past the threshold: process_gap_or_throw() throws, naming the gap and column") {
        Core core(coreJson(0.00048), false, false, false);
        core.process_data();
        std::string message = "no exception";
        try {
            core.process_gap_or_throw();
        }
        catch (const std::exception& exception) {
            message = exception.what();
        }
        UNSCOPED_INFO(message);
        CHECK(message != "no exception");
        CHECK(message.find("0.00048") != std::string::npos);
        CHECK(message.find("does not fit") != std::string::npos);
        // And it must not have left a schema-invalid gap (every derived field null) behind for
        // an inattentive caller to trip over downstream.
        auto gapping = core.get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 1u);
        CHECK_FALSE(gapping[0].get_area().has_value());
    }
}

// ABT #1189: the Core(json) constructor used to CALL process_gap() and drop its bool, so a
// gapping that does not fit its columns was published anyway -- every derived gap field null,
// and a full geometricalDescription on top. MVB++ then machined the geometry it was handed and
// ground the whole centre post of a DR 3.5x1.0 away, silently. The bool stays the adviser-facing
// API (CoreAdviser sweeps candidate gap lengths and skips the ones that do not fit); the
// CONSTRUCTOR is not sweeping anything, it is handed one specific core, so it takes the loud
// variant, process_gap_or_throw().
TEST_CASE("ABT1189_Core_Json_Constructor_Refuses_A_Gapping_That_Does_Not_Fit", "[core][gapping]") {
    // The reported part: a 3.5 mm diameter, 1.0 mm high drum. Its winding column is the groove,
    // E = 0.8 mm (an OPEN_SHAPE column is not doubled), and the record asked for a 1 mm gap.
    auto drumCoreJson = [](double gapLength) {
        json j;
        j["name"] = "DR 3.5x1.0";
        j["functionalDescription"]["type"] = "openShape";
        j["functionalDescription"]["material"] = "3C95";
        j["functionalDescription"]["numberStacks"] = 1;
        j["functionalDescription"]["shape"]["type"] = "custom";
        j["functionalDescription"]["shape"]["family"] = "drum";
        j["functionalDescription"]["shape"]["name"] = "DR 3.5x1.0";
        j["functionalDescription"]["shape"]["dimensions"]["A"] = 0.0035;
        j["functionalDescription"]["shape"]["dimensions"]["B"] = 0.001;
        j["functionalDescription"]["shape"]["dimensions"]["C"] = 0.0018;
        j["functionalDescription"]["shape"]["dimensions"]["D"] = 0.0001;
        j["functionalDescription"]["shape"]["dimensions"]["E"] = 0.0008;
        j["functionalDescription"]["shape"]["dimensions"]["F"] = 0.0001;
        j["functionalDescription"]["gapping"] =
            json::array({{{"type", "subtractive"}, {"length", gapLength}}});
        return j;
    };

    SECTION("1 mm of gap in a 0.8 mm column throws, naming the gap and the column") {
        auto coreJson = drumCoreJson(0.001);
        std::string message = "no exception";
        try {
            Core core(coreJson);
            (void)core;
        }
        catch (const std::exception& exception) {
            message = exception.what();
        }
        UNSCOPED_INFO(message);
        CHECK(message != "no exception");
        CHECK(message.find("0.001000") != std::string::npos);
        CHECK(message.find("does not fit the winding column") != std::string::npos);
        CHECK(message.find("0.000800") != std::string::npos);
    }

    SECTION("a gapping that fits still builds, and still publishes its geometrical description") {
        auto coreJson = drumCoreJson(0.0002);
        Core core(coreJson);
        auto gapping = core.get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 1u);
        CHECK(gapping[0].get_area().has_value());
        CHECK(gapping[0].get_coordinates().has_value());
        REQUIRE(gapping[0].get_distance_closest_normal_surface().has_value());
        CHECK_THAT(*gapping[0].get_distance_closest_normal_surface(),
                   Catch::Matchers::WithinAbs(0.0008 / 2 - 0.0002 / 2, 1e-9));
        REQUIRE(core.get_geometrical_description().has_value());
        CHECK(core.get_geometrical_description()->size() > 0u);
    }

    SECTION("an ungapped core still gets its residual gap and builds") {
        auto coreJson = drumCoreJson(0.001);
        coreJson["functionalDescription"]["gapping"] = json::array();
        Core core(coreJson);
        auto gapping = core.get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 1u);  // the synthesized residual gap of the single column
        CHECK(gapping[0].get_type() == GapType::RESIDUAL);
        CHECK(gapping[0].get_area().has_value());
    }
}

// ABT #1190: distribute_and_process_gap() spaces DISTRIBUTED gaps by columnHeight/(n+1) on their
// CENTRES, and its fit check used to read nonResidualGaps[0] only -- so a list of unequal gaps
// was emitted OVERLAPPING (a short slab landing inside a long one), every gap after the first
// carried the FIRST gap's clearance, and a gapping whose lengths sum to more than the whole
// column reported no failure at all. The layout of a gapping that FITS is unchanged (the
// coordinates and clearances below are pinned to what MKF emitted before this change, so no
// reluctance moves); what is new is that every gap's own length is checked, their sum is checked
// against the column height, and an overlapping pair is refused by name.
TEST_CASE("ABT1190_Distributed_Gapping_Checks_Every_Gap_Length", "[core][gapping]") {
    auto gappedCoreJson = [](std::string shapeName, std::vector<double> gapLengths) {
        json j;
        j["name"] = shapeName + " - distributed";
        j["functionalDescription"]["type"] = "twoPieceSet";
        j["functionalDescription"]["material"] = "3C95";
        j["functionalDescription"]["numberStacks"] = 1;
        j["functionalDescription"]["shape"] = shapeName;
        j["functionalDescription"]["gapping"] = json::array();
        for (auto gapLength : gapLengths) {
            j["functionalDescription"]["gapping"].push_back({{"type", "subtractive"}, {"length", gapLength}});
        }
        return j;
    };

    SECTION("RM 5/8 with 1 / 0.5 / 2 mm: the overlapping pair is named and the gapping refused") {
        auto coreJson = gappedCoreJson("RM 5/8", {0.001, 0.0005, 0.002});
        Core core(coreJson, false, false, false);
        core.process_data();
        // The 3.8 mm central column of the bug report: centres land at -0.95 / 0 / +0.95 mm, so
        // the 2 mm gap at +0.95 mm swallows the 0.5 mm one at 0.
        auto columns = core.get_processed_description().value().get_columns();
        REQUIRE_THAT(columns[0].get_height(), Catch::Matchers::WithinAbs(0.0038, 1e-9));
        CHECK_FALSE(core.process_gap());
        REQUIRE(core.get_last_gap_processing_failure().has_value());
        auto message = core.get_last_gap_processing_failure().value();
        UNSCOPED_INFO(message);
        CHECK(message.find("overlap") != std::string::npos);
        // Names the PAIR: both indices and both lengths.
        CHECK(message.find("index 1") != std::string::npos);
        CHECK(message.find("index 2") != std::string::npos);
        CHECK(message.find("0.000500") != std::string::npos);
        CHECK(message.find("0.002000") != std::string::npos);

        // ... and nothing is published: the gaps keep their null derived fields.
        auto gapping = core.get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 3u);
        CHECK_FALSE(gapping[0].get_area().has_value());

        // The same failure is loud through process_gap_or_throw(), and through the constructor.
        CHECK_THROWS(core.process_gap_or_throw());
        CHECK_THROWS([&]() { Core throwingCore(coreJson); }());
    }

    SECTION("EL 11/2.0 with 1 + 0.5 + 2 mm in a 2 mm column: 3.5 mm of gap is refused") {
        auto coreJson = gappedCoreJson("EL 11/2.0", {0.001, 0.0005, 0.002});
        Core core(coreJson, false, false, false);
        core.process_data();
        // The column this gapping has to live in really is 2 mm high.
        auto columns = core.get_processed_description().value().get_columns();
        REQUIRE_THAT(columns[0].get_height(), Catch::Matchers::WithinAbs(0.002, 1e-9));
        CHECK_FALSE(core.process_gap());
        REQUIRE(core.get_last_gap_processing_failure().has_value());
        auto message = core.get_last_gap_processing_failure().value();
        UNSCOPED_INFO(message);
        CHECK(message.find("does not fit") != std::string::npos);
        auto gapping = core.get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 3u);
        CHECK_FALSE(gapping[0].get_area().has_value());
    }

    SECTION("a distributed gapping whose gaps all fit is accepted, at exactly today's positions") {
        // Three 1 mm gaps down the 37.8 mm central column of an E 55/21 -- the core of
        // E_55_21_central_distributed_gap_odd. Every number below is what MKF emitted before
        // this change.
        auto coreJson = gappedCoreJson("E 55/21", {0.001, 0.001, 0.001});
        Core core(coreJson, false, false, false);
        core.process_data();
        auto columns = core.get_processed_description().value().get_columns();
        REQUIRE_THAT(columns[0].get_height(), Catch::Matchers::WithinAbs(0.0378, 1e-9));
        REQUIRE(core.process_gap());
        CHECK_FALSE(core.get_last_gap_processing_failure().has_value());
        auto gapping = core.get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 5u);  // three subtractive + one residual per return column
        // columnHeight / (numberGaps + 1) = 37.8 / 4 = 9.45 mm between centres
        CHECK_THAT((*gapping[0].get_coordinates())[1], Catch::Matchers::WithinAbs(-0.00945, 1e-9));
        CHECK_THAT((*gapping[1].get_coordinates())[1], Catch::Matchers::WithinAbs(0.0, 1e-9));
        CHECK_THAT((*gapping[2].get_coordinates())[1], Catch::Matchers::WithinAbs(0.00945, 1e-9));
        CHECK_THAT(*gapping[0].get_distance_closest_normal_surface(), Catch::Matchers::WithinAbs(0.00895, 1e-9));
        CHECK_THAT(*gapping[1].get_distance_closest_normal_surface(), Catch::Matchers::WithinAbs(0.0184, 1e-9));
        CHECK_THAT(*gapping[2].get_distance_closest_normal_surface(), Catch::Matchers::WithinAbs(0.00895, 1e-9));
        for (auto& gap : gapping) {
            CHECK(gap.get_area().has_value());
        }
    }

    SECTION("unequal gap lengths that do NOT overlap are accepted, each with its own clearance") {
        // 1 mm and 0.5 mm, 12.6 mm apart on the same 37.8 mm column: no overlap, and each gap's
        // distance to the closest normal surface comes from ITS OWN length. Reading
        // nonResidualGaps[0] only gave the 0.5 mm gap the 1 mm gap's clearance.
        auto coreJson = gappedCoreJson("E 55/21", {0.001, 0.0005});
        Core core(coreJson, false, false, false);
        core.process_data();
        REQUIRE(core.process_gap());
        auto gapping = core.get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 4u);
        CHECK_THAT((*gapping[0].get_coordinates())[1], Catch::Matchers::WithinAbs(-0.0063, 1e-9));
        CHECK_THAT((*gapping[1].get_coordinates())[1], Catch::Matchers::WithinAbs(0.0063, 1e-9));
        CHECK_THAT(*gapping[0].get_distance_closest_normal_surface(), Catch::Matchers::WithinAbs(0.0126 - 0.0005, 1e-9));
        CHECK_THAT(*gapping[1].get_distance_closest_normal_surface(), Catch::Matchers::WithinAbs(0.0126 - 0.00025, 1e-9));
    }
}

// Every core in the shipped catalogue must be constructible. This is what would have caught the
// seven bad records at the source instead of leaving them to break whichever consumer swept the
// full catalogue first (the core cross-referencer, which sets use_only_cores_in_stock(false)).
TEST_CASE("Test_All_Catalogue_Cores_Have_Feasible_Gapping", "[core][gapping][catalog]") {
    settings.reset();
    settings.set_use_only_cores_in_stock(false);
    clear_databases();
    load_cores();
    auto& cores = OpenMagnetics::coreDatabase;
    REQUIRE(cores.size() > 1000);
    std::vector<std::string> coresWithoutGapArea;
    for (auto& core : cores) {
        for (auto& gap : core.get_functional_description().get_gapping()) {
            if (!gap.get_area()) {
                coresWithoutGapArea.push_back(core.get_name().value_or("<unnamed>"));
                break;
            }
        }
    }
    if (!coresWithoutGapArea.empty()) {
        std::string joined;
        for (size_t i = 0; i < coresWithoutGapArea.size() && i < 10; ++i) {
            joined += "\n    " + coresWithoutGapArea[i];
        }
        UNSCOPED_INFO(coresWithoutGapArea.size() << " catalogue cores have a gap with no area:" << joined);
    }
    CHECK(coresWithoutGapArea.empty());
    settings.reset();
}

// ABT #267/#407: a json -> Core conversion (json::parse(s).get<std::vector<Core>>(), or any
// nlohmann conversion) used to resolve through the base class to MAS's GENERATED
// from_json(json, MagneticCore&), skipping the legacy-form migration that the Core(json)
// constructor applies. The same document therefore produced different objects depending on which
// entry point you happened to use.
//
// It bit on a shape whose family was written "planar e", the pre-1.0 spelling of "planarE".
// Unmigrated, that string matches no enum value, and the generated converter leaves the enum
// DEFAULT-CONSTRUCTED — which is CoreShapeFamily::BLOCK, because block sorts first. So a planar E
// core silently became a "block" core, and the failure surfaced far away as "Unknown shape family:
// block" out of a factory that had never been asked for a block. (block is a declared-but-unused
// future family; nothing in the catalogue has one.)
TEST_CASE("Test_Core_Json_Conversion_Migrates_Legacy_Shape_Family", "[core][migration]") {
    settings.reset();
    clear_databases();

    json coreJson;
    coreJson["name"] = "legacy spelling core";
    coreJson["functionalDescription"] = json();
    coreJson["functionalDescription"]["type"] = "twoPieceSet";
    coreJson["functionalDescription"]["material"] = "3C97";
    coreJson["functionalDescription"]["numberStacks"] = 1;
    coreJson["functionalDescription"]["gapping"] = json::array();
    // The pre-1.0 spelling, exactly as it appears in older inventories.
    coreJson["functionalDescription"]["shape"] = json{
        {"name", "E 18/4/10"},
        {"family", "planar e"},
        {"type", "standard"},
        {"magneticCircuit", "open"},
        {"dimensions", json{
            {"A", {{"minimum", 0.01765}, {"maximum", 0.01835}}},
            {"B", {{"minimum", 0.0039},  {"maximum", 0.0041}}},
            {"C", {{"minimum", 0.0098},  {"maximum", 0.0102}}},
            {"D", {{"minimum", 0.0019},  {"maximum", 0.0021}}},
            {"E", {{"minimum", 0.0137},  {"maximum", 0.0143}}},
            {"F", {{"minimum", 0.0039},  {"maximum", 0.0041}}},
        }},
    };

    // Both entry points must agree, and both must say planar E rather than block.
    OpenMagnetics::Core constructedCore(coreJson);
    CHECK(constructedCore.get_shape_family() == CoreShapeFamily::PLANAR_E);

    auto convertedCore = coreJson.get<OpenMagnetics::Core>();
    CHECK(convertedCore.get_shape_family() == CoreShapeFamily::PLANAR_E);

    // And a family string that is not in the enum at all must be refused by name, rather than
    // quietly becoming value 0 the way "planar e" used to.
    json unknownFamilyJson = coreJson;
    unknownFamilyJson["functionalDescription"]["shape"]["family"] = "not a real family";
    std::string message;
    try {
        auto rejected = unknownFamilyJson.get<OpenMagnetics::Core>();
        message = "no exception";
    }
    catch (const std::exception& exception) {
        message = exception.what();
    }
    UNSCOPED_INFO(message);
    CHECK(message.find("not a real family") != std::string::npos);
    CHECK(message.find("E 18/4/10") != std::string::npos);
    settings.reset();
}

TEST_CASE("ABT644_Short_Gapping_List_Pads_With_Residual_Not_By_Repeating_Last",
          "[constructive-model][core][gapping]") {
    // A gapping list SHORTER than the column count used to be padded by repeating its LAST entry,
    // type included. One {subtractive, L} on a three-column core therefore became a subtractive gap
    // of length L in EVERY column -- a core ground on all three legs. The lateral gaps then sat in
    // parallel with the central one, so the reluctance was far too high and the core came back
    // 1.7-1.8x less inductive than the caller asked for, silently.
    //
    // The contract is that the gaps given map onto the columns in order (central column first) and
    // every remaining column gets a RESIDUAL gap. That is also exactly how all 2139 gapped cores in
    // the catalogue are written: [subtractive, residual, residual].
    auto constants = Constants();

    for (auto shapeName : {std::string("PQ 26/25"), std::string("E 42/21/20"),
                           std::string("ETD 29/16/10"), std::string("RM 10")}) {
        json coreJson;
        coreJson["name"] = "gapping test " + shapeName;
        coreJson["functionalDescription"] = json();
        coreJson["functionalDescription"]["type"] = "two-piece set";
        coreJson["functionalDescription"]["material"] = "3C95";
        coreJson["functionalDescription"]["shape"] = shapeName;
        coreJson["functionalDescription"]["numberStacks"] = 1;
        coreJson["functionalDescription"]["gapping"] = json::array({
            json{{"type", "subtractive"}, {"length", 0.0005}}});

        OpenMagnetics::Core core(coreJson);
        auto gapping = core.get_functional_description().get_gapping();
        auto columns = core.get_processed_description().value().get_columns();

        UNSCOPED_INFO("shape: " << shapeName);
        // one gap per column, however many columns the shape has
        REQUIRE(gapping.size() == columns.size());
        REQUIRE(columns.size() > 1);

        // the stated gap lands on the central column...
        CHECK(columns[0].get_type() == ColumnType::CENTRAL);
        CHECK(gapping[0].get_type() == GapType::SUBTRACTIVE);
        CHECK_THAT(gapping[0].get_length(),
                   Catch::Matchers::WithinRel(0.0005, 1e-9));

        // ...and every other column gets a residual gap, NOT a copy of the subtractive one
        for (size_t i = 1; i < gapping.size(); ++i) {
            UNSCOPED_INFO("column index: " << i);
            CHECK(gapping[i].get_type() == GapType::RESIDUAL);
            CHECK_THAT(gapping[i].get_length(),
                       Catch::Matchers::WithinRel(constants.residualGap, 1e-9));
        }
    }
}

TEST_CASE("ABT644_Short_Gapping_List_Matches_The_Explicit_Spelling",
          "[constructive-model][core][gapping]") {
    // The one-entry form must be equivalent to spelling the residual gaps out by hand -- that
    // equivalence is the whole point, and it is what the bug broke. Checked on the derived gap
    // geometry, not just the lengths, and against the resulting magnetising inductance.
    auto build = [](json gapping) {
        json coreJson;
        coreJson["name"] = "gapping equivalence";
        coreJson["functionalDescription"] = json();
        coreJson["functionalDescription"]["type"] = "two-piece set";
        coreJson["functionalDescription"]["material"] = "3C95";
        coreJson["functionalDescription"]["shape"] = "PQ 26/25";
        coreJson["functionalDescription"]["numberStacks"] = 1;
        coreJson["functionalDescription"]["gapping"] = gapping;
        return OpenMagnetics::Core(coreJson);
    };

    auto implicitCore = build(json::array({json{{"type", "subtractive"}, {"length", 0.0005}}}));
    auto explicitCore = build(json::array({
        json{{"type", "subtractive"}, {"length", 0.0005}},
        json{{"type", "residual"}, {"length", Constants().residualGap}},
        json{{"type", "residual"}, {"length", Constants().residualGap}}}));

    auto a = implicitCore.get_functional_description().get_gapping();
    auto b = explicitCore.get_functional_description().get_gapping();
    REQUIRE(a.size() == b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        UNSCOPED_INFO("gap index: " << i);
        CHECK(a[i].get_type() == b[i].get_type());
        CHECK_THAT(a[i].get_length(), Catch::Matchers::WithinRel(b[i].get_length(), 1e-9));
        CHECK_THAT(a[i].get_area().value(),
                   Catch::Matchers::WithinRel(b[i].get_area().value(), 1e-9));
        // Exact now. These two spellings land in different branches of
        // distribute_and_process_gap, and the branches used to disagree here: one subtracted half
        // the residual gap's length, the other ignored it (0.0080475 vs 0.0080500 on PQ 26/25).
        // Both now use (columnHeight - gapLength)/2, which is what the quantity means. ABT #644.
        CHECK_THAT(a[i].get_distance_closest_normal_surface().value(),
                   Catch::Matchers::WithinRel(b[i].get_distance_closest_normal_surface().value(),
                                              1e-9));
        // Including the AXIAL position. These two spellings used to reach different placement
        // paths and disagree by half a gap in y -- one centred the lone gap on the mating plane,
        // the other put it in one half. A ground gap is always machined into a single half, so
        // both now place it there and the whole coordinate triple must match. ABT #644.
        for (size_t axis : {0, 1, 2}) {
            UNSCOPED_INFO("axis: " << axis);
            CHECK_THAT(a[i].get_coordinates().value()[axis],
                       Catch::Matchers::WithinAbs(b[i].get_coordinates().value()[axis], 1e-12));
        }
    }

    // And the inductance must agree. Before the fix the implicit form read ~0.59x the explicit one
    // on this shape, which is the error that made this visible in the first place.
    auto coil = OpenMagneticsTesting::get_quick_coil(
        std::vector<int64_t>({10}), std::vector<int64_t>({1}), "PQ 26/25");
    MagnetizingInductance magnetizingInductance;
    auto implicitInductance = magnetizingInductance
        .calculate_inductance_from_number_turns_and_gapping(implicitCore, coil)
        .get_magnetizing_inductance().get_nominal().value();
    auto explicitInductance = magnetizingInductance
        .calculate_inductance_from_number_turns_and_gapping(explicitCore, coil)
        .get_magnetizing_inductance().get_nominal().value();
    UNSCOPED_INFO("implicit: " << implicitInductance << "  explicit: " << explicitInductance);
    CHECK_THAT(implicitInductance, Catch::Matchers::WithinRel(explicitInductance, 1e-9));
}

TEST_CASE("Gap_Given_With_Coordinates_Stays_There", "[constructive-model][core][gapping]") {
    // ABT #2759. A gap that comes with coordinates stays where it was given, even when other gaps of the
    // same core come without (those are placed as usual) or its x misses the column centre (it goes to
    // the nearest column). Before, either case re-placed EVERY gap, and a 4 mm ground gap given centred
    // on the mating plane of an ETD 49 moved to y = +2 mm.
    auto build = [](json gapping) {
        json coreJson;
        coreJson["name"] = "gap given with coordinates";
        coreJson["functionalDescription"] = json();
        coreJson["functionalDescription"]["type"] = "two-piece set";
        coreJson["functionalDescription"]["material"] = "N87";
        coreJson["functionalDescription"]["shape"] = "ETD 49/25/16";
        coreJson["functionalDescription"]["numberStacks"] = 1;
        coreJson["functionalDescription"]["gapping"] = gapping;
        return OpenMagnetics::Core(coreJson);
    };
    const double gapLength = 0.004;
    const double residualGap = Constants().residualGap;

    SECTION("Some gaps without coordinates") {
        auto core = build(json::array({
            json{{"type", "subtractive"}, {"length", gapLength}, {"coordinates", {0, 0, 0}}},
            json{{"type", "residual"}, {"length", residualGap}},
            json{{"type", "residual"}, {"length", residualGap}}}));
        auto gapping = core.get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 3);
        CHECK(gapping[0].get_type() == GapType::SUBTRACTIVE);
        CHECK_THAT(gapping[0].get_coordinates().value()[0], Catch::Matchers::WithinAbs(0, 1e-12));
        CHECK_THAT(gapping[0].get_coordinates().value()[1], Catch::Matchers::WithinAbs(0, 1e-12));

        // The same gapping spelled out in full, residual gaps in their lateral columns, processes the same.
        auto columns = core.get_columns();
        json full = json::array({json{{"type", "subtractive"}, {"length", gapLength}, {"coordinates", {0, 0, 0}}}});
        for (auto& column : columns) {
            if (column.get_type() == ColumnType::LATERAL) {
                full.push_back(json{{"type", "residual"}, {"length", residualGap}, {"coordinates", column.get_coordinates()}});
            }
        }
        auto fullGapping = build(full).get_functional_description().get_gapping();
        REQUIRE(fullGapping.size() == gapping.size());
        for (size_t i = 0; i < gapping.size(); ++i) {
            UNSCOPED_INFO("gap index: " << i);
            CHECK(gapping[i].get_type() == fullGapping[i].get_type());
            CHECK_THAT(gapping[i].get_distance_closest_normal_surface().value(),
                       Catch::Matchers::WithinAbs(fullGapping[i].get_distance_closest_normal_surface().value(), 1e-12));
            for (size_t axis : {0, 1, 2}) {
                CHECK_THAT(gapping[i].get_coordinates().value()[axis],
                           Catch::Matchers::WithinAbs(fullGapping[i].get_coordinates().value()[axis], 1e-12));
            }
        }
    }

    SECTION("A gap whose x misses its column centre goes to the nearest column") {
        auto probe = build(json::array({json{{"type", "subtractive"}, {"length", gapLength}}}));
        json gappingJson = json::array({json{{"type", "subtractive"}, {"length", gapLength}, {"coordinates", {0.0005, 0, 0}}}});
        for (auto& column : probe.get_columns()) {
            if (column.get_type() == ColumnType::LATERAL) {
                gappingJson.push_back(json{{"type", "residual"}, {"length", residualGap}, {"coordinates", column.get_coordinates()}});
            }
        }
        auto gapping = build(gappingJson).get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 3);
        CHECK(gapping[0].get_type() == GapType::SUBTRACTIVE);
        CHECK_THAT(gapping[0].get_coordinates().value()[0], Catch::Matchers::WithinAbs(0, 1e-12));
        CHECK_THAT(gapping[0].get_coordinates().value()[1], Catch::Matchers::WithinAbs(0, 1e-12));
    }

    SECTION("A given gap the layout has no place for is refused") {
        // A residual gap given in the central column, whose ground gap comes without coordinates: the layout
        // puts the ground gap there and residual gaps only in the laterals.
        CHECK_THROWS_AS(build(json::array({
                            json{{"type", "subtractive"}, {"length", gapLength}},
                            json{{"type", "residual"}, {"length", residualGap}, {"coordinates", {0, 0, 0}}},
                            json{{"type", "residual"}, {"length", residualGap}}})),
                        GapException);
    }
}

TEST_CASE("ABT644_Gap_Type_Decides_Where_The_Gap_Goes", "[constructive-model][core][gapping]") {
    // The gapping array is a vocabulary, and TYPE -- not position, not count -- decides which
    // column a gap lands on. The factory helpers define it:
    //     create_ground_gapping(L, n)         1 SUBTRACTIVE + (n-1) RESIDUAL
    //     create_distributed_gapping(L, N, n) N SUBTRACTIVE + (n-1) RESIDUAL
    //     create_spacer_gapping(L, n)         n ADDITIVE
    // So SUBTRACTIVE is always ground out of the CENTRAL column -- several of them are one
    // distributed gap spaced down that column, never one gap per leg -- while ADDITIVE is a shim
    // between the halves and therefore separates EVERY column.
    auto constants = Constants();
    const double L = 0.0005;

    auto build = [](json gapping) {
        json coreJson;
        coreJson["name"] = "gap vocabulary";
        coreJson["functionalDescription"] = json();
        coreJson["functionalDescription"]["type"] = "two-piece set";
        coreJson["functionalDescription"]["material"] = "3C95";
        coreJson["functionalDescription"]["shape"] = "PQ 26/25";
        coreJson["functionalDescription"]["numberStacks"] = 1;
        coreJson["functionalDescription"]["gapping"] = gapping;
        return OpenMagnetics::Core(coreJson);
    };
    auto sub = [&](double l) { return json{{"type", "subtractive"}, {"length", l}}; };
    auto add = [&](double l) { return json{{"type", "additive"}, {"length", l}}; };
    auto res = [&]() { return json{{"type", "residual"}, {"length", constants.residualGap}}; };

    auto countOfType = [](std::vector<CoreGap> const& g, GapType t) {
        size_t n = 0;
        for (auto const& x : g) if (x.get_type() == t) ++n;
        return n;
    };

    SECTION("three subtractive gaps are a DISTRIBUTED gap in the central column, not one per leg") {
        auto gapping = build(json::array({sub(L), sub(L), sub(L)}))
                           .get_functional_description().get_gapping();
        // three in the centre plus a residual on each of the two return columns
        REQUIRE(gapping.size() == 5);
        CHECK(countOfType(gapping, GapType::SUBTRACTIVE) == 3);
        CHECK(countOfType(gapping, GapType::RESIDUAL) == 2);
        // all three subtractive gaps share the central column's x, and are spread in y
        std::vector<double> heights;
        for (auto const& g : gapping) {
            if (g.get_type() != GapType::SUBTRACTIVE) continue;
            CHECK_THAT(g.get_coordinates().value()[0], Catch::Matchers::WithinAbs(0.0, 1e-12));
            heights.push_back(g.get_coordinates().value()[1]);
        }
        REQUIRE(heights.size() == 3);
        std::sort(heights.begin(), heights.end());
        CHECK(heights[0] < heights[1]);
        CHECK(heights[1] < heights[2]);
        CHECK_THAT(heights[1], Catch::Matchers::WithinAbs(0.0, 1e-12));

        // and it must agree with the hand-built form, which is what callers use today
        auto explicitForm = build(json::array({sub(L), sub(L), sub(L), res(), res()}))
                                .get_functional_description().get_gapping();
        REQUIRE(explicitForm.size() == gapping.size());
        for (size_t i = 0; i < gapping.size(); ++i) {
            UNSCOPED_INFO("gap index: " << i);
            CHECK(gapping[i].get_type() == explicitForm[i].get_type());
            CHECK_THAT(gapping[i].get_length(),
                       Catch::Matchers::WithinRel(explicitForm[i].get_length(), 1e-9));
            for (size_t axis = 0; axis < 3; ++axis) {
                CHECK_THAT(gapping[i].get_coordinates().value()[axis],
                           Catch::Matchers::WithinAbs(
                               explicitForm[i].get_coordinates().value()[axis], 1e-12));
            }
        }
    }

    SECTION("a spacer separates EVERY column, however few additive gaps are given") {
        // one additive gap is still a shim between the halves: all three columns are pushed apart
        auto shortForm = build(json::array({add(L)}))
                             .get_functional_description().get_gapping();
        auto fullForm = build(json::array({add(L), add(L), add(L)}))
                            .get_functional_description().get_gapping();
        REQUIRE(shortForm.size() == 3);
        REQUIRE(fullForm.size() == 3);
        CHECK(countOfType(shortForm, GapType::ADDITIVE) == 3);
        CHECK(countOfType(fullForm, GapType::ADDITIVE) == 3);
        CHECK(countOfType(shortForm, GapType::RESIDUAL) == 0);
        for (size_t i = 0; i < shortForm.size(); ++i) {
            UNSCOPED_INFO("gap index: " << i);
            CHECK(shortForm[i].get_type() == fullForm[i].get_type());
            CHECK_THAT(shortForm[i].get_length(),
                       Catch::Matchers::WithinRel(fullForm[i].get_length(), 1e-9));
        }
    }

    SECTION("one subtractive gap is a ground gap: centre only, residual on the laterals") {
        auto gapping = build(json::array({sub(L)})).get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 3);
        CHECK(countOfType(gapping, GapType::SUBTRACTIVE) == 1);
        CHECK(countOfType(gapping, GapType::RESIDUAL) == 2);
        CHECK(gapping[0].get_type() == GapType::SUBTRACTIVE);
        CHECK_THAT(gapping[0].get_coordinates().value()[0], Catch::Matchers::WithinAbs(0.0, 1e-12));
        // ground into ONE half -- cheaper than machining both by half the gap each -- so the gap
        // spans 0..L and sits half a gap off the mating plane, never straddling it
        CHECK_THAT(gapping[0].get_coordinates().value()[1],
                   Catch::Matchers::WithinRel(L / 2, 1e-9));
        auto columnHeight = build(json::array({sub(L)}))
                                .get_processed_description().value().get_columns()[0].get_height();
        CHECK_THAT(gapping[0].get_distance_closest_normal_surface().value(),
                   Catch::Matchers::WithinRel(columnHeight / 2 - L / 2, 1e-6));
    }

    SECTION("an all-residual list stays one residual gap per column") {
        auto gapping = build(json::array({res(), res(), res()}))
                           .get_functional_description().get_gapping();
        REQUIRE(gapping.size() == 3);
        CHECK(countOfType(gapping, GapType::RESIDUAL) == 3);
    }
}

TEST_CASE("Toroid_Coating_Is_Resolved_Per_Material_Family", "[core][coating][abt964]") {
    // Which jacket a toroid carries, and how thick, is a property of the ceramic it is pressed
    // from. Epoxy on a FERRITE ring core is ~3x the film on a powder toroid, and the two families
    // cross over from parylene to epoxy at DIFFERENT sizes -- TDK puts a ferrite ring core's at
    // R 9.53 and Magnetics' ferrite catalogue agrees (coating code Y up to 7.62 mm OD, code Z
    // from 9.53 mm), while Micrometals/Fair-Rite put a powder toroid's at 0.20". Both thickness
    // numbers are tolerance-free: they compare a coated limit against the UNCOATED limit in the
    // same direction, so the bare core's dimensional tolerance cancels instead of being counted
    // as coating. TDK R 50.0x30.0x20.0 yields 0.400 mm on all three axes that way, matching the
    // "< 0.4 mm" it states; Ferroxcube draws its TN jacket at ~0.3 mm.
    auto toroid = [](const std::string& shape, const std::string& material, const std::string& coating = "") {
        json coreJson;
        coreJson["functionalDescription"]["type"] = "toroidal";
        coreJson["functionalDescription"]["material"] = material;
        coreJson["functionalDescription"]["shape"] = shape;
        coreJson["functionalDescription"]["gapping"] = json::array();
        coreJson["functionalDescription"]["numberStacks"] = 1;
        if (!coating.empty()) {
            coreJson["functionalDescription"]["coating"] = coating;
        }
        return Core(coreJson, true);
    };
    auto defaults = Defaults();

    // Ferrite past TDK's R 9.53 crossover: the epoxy-sized tier, and an "epoxy" jacket resolves
    // to the drawn ferrite ring-core thickness.
    auto ferriteLarge = toroid("T 25/15/10", "N97");
    REQUIRE(ferriteLarge.is_ferrite_core());
    REQUIRE_FALSE(ferriteLarge.get_default_toroid_coating_is_parylene());
    REQUIRE_THAT(toroid("T 25/15/10", "N97", "epoxy").get_coating_thickness(),
                 Catch::Matchers::WithinAbs(defaults.defaultFerriteEpoxyCoreCoatingThickness, 1e-12));

    // THE CASE A SINGLE SHARED THRESHOLD GOT WRONG. One shape, 6,3 mm across, sits between the
    // two crossovers: past 0.20" so a POWDER toroid of that size is in the epoxy tier, but short
    // of R 9.53 so a FERRITE one is still in the parylene (small, tumbled-edge) tier.
    auto ferriteMid = toroid("T 6.3/3.8/2.5", "N97");
    REQUIRE(ferriteMid.is_ferrite_core());
    REQUIRE(ferriteMid.get_default_toroid_coating_is_parylene());

    auto powderMid = toroid("T 6.3/3.8/2.5", "Kool M\u00b5 26");
    REQUIRE_FALSE(powderMid.is_ferrite_core());
    REQUIRE_FALSE(powderMid.get_default_toroid_coating_is_parylene());
    REQUIRE_THAT(toroid("T 6.3/3.8/2.5", "Kool M\u00b5 26", "epoxy").get_coating_thickness(),
                 Catch::Matchers::WithinAbs(defaults.defaultEpoxyCoreCoatingThickness, 1e-12));
    REQUIRE_THAT(toroid("T 6.3/3.8/2.5", "N97", "parylene").get_coating_thickness(),
                 Catch::Matchers::WithinAbs(defaults.defaultParyleneCoreCoatingThickness, 1e-12));

    // None of them declares a coating, so all of them are bare: the tier picks the edge radius,
    // never an invented jacket.
    REQUIRE(ferriteLarge.get_coating_thickness() == 0.0);
    REQUIRE(ferriteMid.get_coating_thickness() == 0.0);
    REQUIRE(powderMid.get_coating_thickness() == 0.0);
}

TEST_CASE("Unprocessed toroid still resolves its ring edge", "[core][coating][abt964][regression]") {
    // REGRESSION. get_toroid_edge_radius() read the processed columns through
    //     const auto& columns = get_processed_description()->get_columns();
    // and get_processed_description() hands the optional back BY VALUE, so that reference pointed
    // into a temporary that was already gone. Undefined behaviour does not fail loudly: this build
    // read it fine, while asgard's WASM read it back EMPTY and threw "Toroid has no processed
    // column" for every catalogue toroid -- all 236 CMCs and El Choker's graph panel with them.
    //
    // The path that exposed it is the one autocomplete takes: a MAS record from the catalogue
    // carries no processedDescription, so the core arrives unprocessed and create_quick_bobbin
    // processes it on the way through. Build it that way here rather than pre-processing.
    json coreJson;
    coreJson["functionalDescription"]["type"] = "toroidal";
    coreJson["functionalDescription"]["material"] = "N97";
    coreJson["functionalDescription"]["shape"] = "T 25/15/10";
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["numberStacks"] = 1;
    Core unprocessed(coreJson, true);
    unprocessed.set_processed_description(std::nullopt);
    REQUIRE_FALSE(unprocessed.get_processed_description());

    auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(unprocessed, false);
    REQUIRE(bobbin.get_processed_description());
    REQUIRE(bobbin.get_column_corner_radius() > 0);

    // And the same core, processed up front, must agree: the datum is a property of the part,
    // not of the order the caller happened to build it in.
    Core processed(coreJson, true);
    auto processedBobbin = OpenMagnetics::Bobbin::create_quick_bobbin(processed, false);
    REQUIRE_THAT(bobbin.get_column_corner_radius(),
                 Catch::Matchers::WithinRel(processedBobbin.get_column_corner_radius(), 1e-12));
}

// ABT #995: a UT core is a U closed by a flat bar — the T — which is the same construction as
// the UI beside it in the family cascade. With no entry it fell to the TWO_PIECE_SET default
// and was mirrored, doubling the effective magnetic path.
//
// The failure is SILENT, which is why it survived: a toroid wrongly typed twoPieceSet throws
// bad_optional_access, while a UT returns entirely plausible numbers. It was found by
// measuring a datasheet against the engine, not by anything failing.
TEST_CASE("Test_Core_Type_UT_Is_Piece_And_Plate", "[core][core-type]") {
    settings.reset();

    // The family cascade lives in Core(CoreShape, material) — the constructor that BUILDS a
    // core from a shape. (Core(MagneticCore) requires the type in the json and does not derive
    // one, which is why a producer must state it.)
    auto coreShape = OpenMagnetics::find_core_shape_by_name("UT 20");
    Core core(coreShape, OpenMagnetics::find_core_material_by_name("3C95"));

    // A U piece closed by a flat bar — the same as UI, not a mirrored two-piece set and not a
    // single solid. US 11,749,439 describes the construction as "a U-shaped core and I-shaped
    // core ... the I-shaped core connecting both leg portions of the U-shaped core to form a
    // closed magnetic path", and UT parts are wound on a bobbin, which a one-piece core could
    // not accept.
    //
    // "Closed rectangular ferrite core" on a UT choke datasheet, and magneticCircuit: closed on
    // the MAS shape record, describe the assembled CIRCUIT — not the piece count. That is the
    // exact confusion Core.cpp's cascade comment warns about for UI/PQI.
    CHECK(core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE);

    // And it must show in the physics: mirrored, a UT reports ~106 mm of effective length for
    // a core whose real path is ~53 mm (the WE-FC datasheets state 53).
    core.process_data();
    REQUIRE(core.get_processed_description());
    auto effective = core.get_processed_description()->get_effective_parameters();
    CHECK_THAT(effective.get_effective_length() * 1000, Catch::Matchers::WithinRel(53.20, 0.02));
}


// Same class as the UT case above (ABT #995): an EI core is an E piece closed by an I bar —
// the family the records themselves name "E+I" — and it had no entry in the cascade either,
// so it fell to TWO_PIECE_SET and was mirrored. ET 20 reported le 99.51 mm against the
// 49.76 mm a piece-and-plate gives, the same exact factor of two.
//
// Found by the heimdall CMC pipeline while adding ET 20 to MAS, immediately after the UT
// fix — the same gap, one family over, which is why this test exists beside that one rather
// than as an afterthought in it.
TEST_CASE("Test_Core_Type_EI_Is_Piece_And_Plate", "[core][core-type]") {
    settings.reset();

    // An EI core is an E piece closed by an I bar — the same construction as the UI already
    // in the cascade, and the family our own records name "E+I". It had no entry either, so
    // it fell to TWO_PIECE_SET and was mirrored: on ET 20, le 99.51 mm against the 49.76 mm a
    // piece-and-plate gives — the same exact factor of two as the UT case above.
    //
    // The shape is built INLINE rather than looked up, because MAS ships no `ei` record yet
    // (ET 20 is being added). So this asserts the family->type derivation only; the effective
    // length is deliberately NOT asserted, since pinning it would mean embedding dimensions
    // here that belong in MAS. Add the le assertion, as the UT test has, once an ei shape is
    // published — a type-only test would pass through a regression that keeps the enum and
    // changes the mirroring.
    CoreShape shape;
    shape.set_family(CoreShapeFamily::EI);
    shape.set_name("EI test shape");
    shape.set_type(FunctionalDescriptionType::CUSTOM);
    shape.set_dimensions(std::map<std::string, Dimension>{
        {"A", 0.0404}, {"B", 0.0202}, {"C", 0.0128},
        {"D", 0.0101}, {"E", 0.0202}, {"F", 0.0128},
    });

    Core core(shape, OpenMagnetics::find_core_material_by_name("3C95"));
    CHECK(core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE);
}

// ABT #1002: a moulded body pressed from more than one powder. The piece exposes its IEC sections
// grouped by the pressing that carries them -- post, cover, base -- and the single-material
// constants are the SUM of those regions, so the two views can never disagree.
TEST_CASE("Test_Molded_Region_Constants_Sum_To_Piece", "[core][molded][abt-1002]") {
    settings.reset();
    clear_databases();
    json shapeJson = {
        {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "molded"},
        {"aliases", json::array()}, {"name", "MAPI-like 4020"},
        {"dimensions", {
            {"A", {{"nominal", 0.0041}}}, {"B", {{"nominal", 0.0021}}}, {"C", {{"nominal", 0.0041}}},
            {"D", {{"nominal", 0.0014}}}, {"E", {{"nominal", 0.0030}}}, {"F", {{"nominal", 0.0012}}}}}
    };
    json coreJson;
    coreJson["functionalDescription"] = {
        {"type", "closedShape"}, {"material", "Kool Mµ 26"}, {"shape", shapeJson},
        {"gapping", json::array()}, {"numberStacks", 1}};
    Core core(coreJson);
    auto corePiece = CorePiece::factory(core.resolve_shape());
    auto regions = corePiece->get_region_shape_constants();
    REQUIRE(regions.has_value());
    REQUIRE(regions->size() == 3);
    CHECK((*regions)[0].name == "post");
    CHECK((*regions)[1].name == "cover");
    CHECK((*regions)[2].name == "base");

    auto [c1, c2, minimumArea] = corePiece->get_shape_constants();
    double c1Sum = 0;
    double c2Sum = 0;
    double minimumAreaOfRegions = std::numeric_limits<double>::max();
    for (auto& region : *regions) {
        CHECK(region.c1 > 0);
        CHECK(region.c2 > 0);
        CHECK(region.minimumArea > 0);
        c1Sum += region.c1;
        c2Sum += region.c2;
        minimumAreaOfRegions = std::min(minimumAreaOfRegions, region.minimumArea);
    }
    CHECK_THAT(c1Sum, Catch::Matchers::WithinRel(c1, 1e-12));
    CHECK_THAT(c2Sum, Catch::Matchers::WithinRel(c2, 1e-12));
    CHECK_THAT(minimumAreaOfRegions, Catch::Matchers::WithinRel(minimumArea, 1e-12));

    // The post region is the axial run through the cavity: D over pi/4 F^2, nothing else.
    double postArea = std::numbers::pi / 4 * pow(0.0012, 2);
    CHECK_THAT((*regions)[0].c1, Catch::Matchers::WithinRel(0.0014 / postArea, 1e-9));
    CHECK_THAT((*regions)[0].minimumArea, Catch::Matchers::WithinRel(postArea, 1e-9));
    // The cover carries the side wall, so it is the longer return path of the two plates.
    CHECK((*regions)[1].c1 > (*regions)[2].c1);
    settings.reset();
}

// ABT #1002: how the material list of a moulded body resolves to its regions, and what the
// reserved non-magnetic name "air" is allowed to mean.
TEST_CASE("Test_Molded_Region_Materials_Resolution", "[core][molded][abt-1002]") {
    settings.reset();
    clear_databases();
    json shapeJson = {
        {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "molded"},
        {"aliases", json::array()}, {"name", "MAPI-like 4020"},
        {"dimensions", {
            {"A", {{"nominal", 0.0041}}}, {"B", {{"nominal", 0.0021}}}, {"C", {{"nominal", 0.0041}}},
            {"D", {{"nominal", 0.0014}}}, {"E", {{"nominal", 0.0030}}}, {"F", {{"nominal", 0.0012}}}}}
    };
    auto coreWithMaterial = [&](json material) {
        json coreJson;
        coreJson["functionalDescription"] = {
            {"type", "closedShape"}, {"material", material}, {"shape", shapeJson},
            {"gapping", json::array()}, {"numberStacks", 1}};
        return Core(coreJson);
    };

    // A bare grade and a one-entry list are one grade everywhere: ONE region entry, so the
    // per-region models stay out of the way of every single-grade moulded core.
    CHECK(coreWithMaterial("Kool Mµ 26").resolve_region_materials().size() == 1);
    CHECK(coreWithMaterial(json::array({"Kool Mµ 26"})).resolve_region_materials().size() == 1);

    // [inner, outer]: the outer powder fills cover AND base.
    auto twoGrades = coreWithMaterial(json::array({"Kool Mµ 60", "Kool Mµ 26"}));
    auto regions = twoGrades.resolve_region_materials();
    REQUIRE(regions.size() == 3);
    CHECK(regions[0].value().get_name() == "Kool Mµ 60");
    CHECK(regions[1].value().get_name() == "Kool Mµ 26");
    CHECK(regions[2].value().get_name() == "Kool Mµ 26");
    // The primary grade is the post's.
    CHECK(twoGrades.resolve_material().get_name() == "Kool Mµ 60");

    // [post, cover, base]
    auto threeGrades = coreWithMaterial(json::array({"Kool Mµ 60", "Kool Mµ 26", "Kool Mµ 40"}));
    regions = threeGrades.resolve_region_materials();
    REQUIRE(regions.size() == 3);
    CHECK(regions[2].value().get_name() == "Kool Mµ 40");

    // A coil on a plastic bobbin: the post is air, and the primary GRADE is then the cover's.
    auto bobbinPost = coreWithMaterial(json::array({"air", "Kool Mµ 26", "Kool Mµ 26"}));
    regions = bobbinPost.resolve_region_materials();
    REQUIRE(regions.size() == 3);
    CHECK_FALSE(regions[0].has_value());
    CHECK(regions[1].value().get_name() == "Kool Mµ 26");
    CHECK(bobbinPost.resolve_material().get_name() == "Kool Mµ 26");
    CHECK(bobbinPost.get_material_name() == "Kool Mµ 26");
    // The drum families have no non-magnetic piece, so the piece list refuses the placeholder.
    CHECK_THROWS(bobbinPost.resolve_materials());

    // What the body cannot be.
    CHECK_THROWS(coreWithMaterial(json::array({"Kool Mµ 26", "Kool Mµ 26", "Kool Mµ 26", "Kool Mµ 26"})).resolve_region_materials());
    CHECK_THROWS(coreWithMaterial(json::array({"Kool Mµ 26", "air"})).resolve_region_materials());
    CHECK_THROWS(coreWithMaterial(json::array({"air"})).resolve_region_materials());
    CHECK_THROWS(coreWithMaterial(json::array({"air", "air", "air"})).resolve_material());
    settings.reset();
}

// ET 20 is published now (MAS e4b90d2, from ACME's ET core catalogue), so the assertion the EI
// test above asks for can be made: a type-only check passes through a regression that keeps the
// enum and changes the mirroring, which is exactly how the UT and EI gaps survived.
TEST_CASE("Test_Core_Type_EI_Effective_Length_ET20", "[core][core-type]") {
    settings.reset();

    auto coreShape = OpenMagnetics::find_core_shape_by_name("ET 20");
    Core core(coreShape, OpenMagnetics::find_core_material_by_name("3C95"));
    CHECK(core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE);

    // Mirrored, ET 20 reports 99.51 mm. ACME publishes 52.10 mm for this core and the WE-FC
    // works documents state the same; MKF's own section decomposition gives 49.76 mm, 4.5 %
    // under the published figure, which is a decomposition difference and not a factor of two.
    core.process_data();
    REQUIRE(core.get_processed_description());
    auto effective = core.get_processed_description()->get_effective_parameters();
    CHECK_THAT(effective.get_effective_length() * 1000, Catch::Matchers::WithinRel(49.76, 0.02));
}


// DRUM_PLATE (ABT #996): the core a wire-wound chip common-mode choke is built on — a rectangular
// drum, two end flanges with a post between them, closed by a flat ferrite lid. Third family in
// the same cascade in as many days, so this asserts the derivation AND that the geometry is
// actually computed, not just that the enum is right.
//
// The shape is built INLINE and its internals are a FIXTURE, not data: the core makers publish
// only the envelope — Phonon Meiwa gives L, W, H1 and H2 and stops — so the flange thickness and
// the post's two dimensions are nobody's published numbers yet. The envelope here is Meiwa's real
// 0805 (2.00 x 1.27 x 0.90 with a 0.30 lid); the three internals are representative and must not
// be read back as a core record. MAS ships no drumPlate shape for the same reason.
TEST_CASE("Test_Core_Type_DrumPlate_Is_Piece_And_Plate", "[core][core-type][smoke-test]") {
    settings.reset();

    CoreShape shape;
    shape.set_family(CoreShapeFamily::DRUM_PLATE);
    shape.set_name("drumPlate test shape");
    shape.set_type(FunctionalDescriptionType::CUSTOM);
    shape.set_dimensions(std::map<std::string, Dimension>{
        {"A", 0.00200}, {"B", 0.00090}, {"C", 0.00127},   // Meiwa 0805 envelope, published
        {"D", 0.00035}, {"F", 0.00030}, {"G", 0.00100},   // fixture: flange, post height, post depth
        {"J", 0.00030},                                    // lid thickness, published
    });

    // A drum closed by a plate, exactly as drumRing and drumSemishielded already derive.
    Core core(shape, OpenMagnetics::find_core_material_by_name("3C95"));
    CHECK(core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE);

    core.process_data();
    REQUIRE(core.get_processed_description());
    auto effective = core.get_processed_description()->get_effective_parameters();

    // The IEC effective area is a C1^2/C2 weighted average over the sections, NOT the smallest
    // of them, so it sits BETWEEN the post it is narrowest at (G x F = 1.00 x 0.30 = 0.30 mm^2)
    // and the widest section the flux passes through (the flange, C x D = 1.27 x 0.35 =
    // 0.44 mm^2). Asserting it could not exceed the post was this test's own first mistake.
    CHECK(effective.get_effective_area() * 1e6 > 0.30 * 0.999);
    CHECK(effective.get_effective_area() * 1e6 < 0.4445 * 1.001);
    // The minimum section IS the post, and that is what a saturation check must use.
    CHECK_THAT(effective.get_minimum_area() * 1e6, Catch::Matchers::WithinRel(0.30, 0.001));
    // The path runs post -> flange -> lid -> flange, so it is longer than the window it spans
    // (A - 2D = 1.30 mm) and shorter than a lap of the whole body.
    CHECK(effective.get_effective_length() * 1000 > 1.30);
    CHECK(effective.get_effective_length() * 1000 < 12.0);
    // Ve = Ae x le, the identity every family here satisfies.
    CHECK_THAT(effective.get_effective_volume(),
               Catch::Matchers::WithinRel(effective.get_effective_area() *
                                          effective.get_effective_length(), 0.02));

    // The winding window MUST carry an area and a shape: a null area is what throws
    // bad_optional_access out of Coil::calculate_filling_factor, days away from here.
    auto windingWindow = core.get_processed_description()->get_winding_windows()[0];
    REQUIRE(windingWindow.get_area());
    CHECK(windingWindow.get_area().value() > 0);

    // And the column the bobbin is derived from is the POST, rectangular, not a round drum post.
    auto column = core.get_processed_description()->get_columns()[0];
    CHECK(column.get_shape() == ColumnShape::RECTANGULAR);
    // F is the column's width (the house letter convention: its extent in the drawn section), G its depth.
    CHECK_THAT(column.get_width(), Catch::Matchers::WithinRel(0.00030, 0.001));
    CHECK_THAT(column.get_depth(), Catch::Matchers::WithinRel(0.00100, 0.001));
}


// Data errors must not become plausible-looking cores — the same discipline drumSemishielded
// applies to its shell envelope. Each of these is a geometry that cannot exist.
TEST_CASE("Test_DrumPlate_Rejects_Impossible_Geometry", "[core][core-type]") {
    settings.reset();

    auto build = [](std::map<std::string, Dimension> dimensions) {
        CoreShape shape;
        shape.set_family(CoreShapeFamily::DRUM_PLATE);
        shape.set_name("drumPlate bad shape");
        shape.set_type(FunctionalDescriptionType::CUSTOM);
        shape.set_dimensions(dimensions);
        Core core(shape, OpenMagnetics::find_core_material_by_name("3C95"));
        core.process_data();
    };

    // flanges consume the whole length, so there is no window to wind in
    CHECK_THROWS(build({{"A", 0.00200}, {"B", 0.00090}, {"C", 0.00127},
                        {"D", 0.00100}, {"F", 0.00030}, {"G", 0.00100}, {"J", 0.00030}}));
    // a post taller than the drum it sits in
    CHECK_THROWS(build({{"A", 0.00200}, {"B", 0.00090}, {"C", 0.00127},
                        {"D", 0.00035}, {"F", 0.00090}, {"G", 0.00100}, {"J", 0.00030}}));
    // a post deeper than the body
    CHECK_THROWS(build({{"A", 0.00200}, {"B", 0.00090}, {"C", 0.00127},
                        {"D", 0.00035}, {"F", 0.00030}, {"G", 0.00200}, {"J", 0.00030}}));
    // no lid: that is a drum, and its circuit does not close
    CHECK_THROWS(build({{"A", 0.00200}, {"B", 0.00090}, {"C", 0.00127},
                        {"D", 0.00035}, {"F", 0.00030}, {"G", 0.00100}, {"J", 0.0}}));
}


// H (ABT #277) is the drum under another name: "H/I-shaped" is how Asian vendors name the drum
// bobbin core, and no catalogue uses "H" for anything else. It must therefore behave as a DRUM
// everywhere, not merely build a drum-shaped piece: the core type, the open-core inductance model
// and the painter all branch on the family, so an H that only reached CorePiece::factory would be
// mirrored as a two-piece set (twice the path) and skip the drum's air-return model. Each
// assertion below is one of the doors an H shape can come in through.
TEST_CASE("Test_H_Family_Is_A_Drum_Alias", "[core][core-type][drum]") {
    settings.reset();
    clear_databases();

    auto drumShape = OpenMagnetics::find_core_shape_by_name("DRH-14X20-4C");
    REQUIRE(drumShape.get_family() == CoreShapeFamily::DRUM);
    auto hShape = drumShape;
    hShape.set_family(CoreShapeFamily::H);
    hShape.set_name("H alias of DRH-14X20-4C");

    // All three registration points, so none of them can be forgotten again (DRUM_PLATE was
    // registered in two of them and missed the third, ABT #996).
    CHECK(CorePiece::is_family_supported(CoreShapeFamily::H));
    CHECK(get_core_shape_family_required_dimensions(CoreShapeFamily::H) ==
          get_core_shape_family_required_dimensions(CoreShapeFamily::DRUM));
    auto drumPiece = CorePiece::factory(drumShape);
    auto hPiece = CorePiece::factory(hShape);
    CHECK(hPiece->get_shape().get_family() == CoreShapeFamily::DRUM);
    CHECK_THAT(hPiece->get_partial_effective_parameters().get_effective_length(),
               Catch::Matchers::WithinRel(drumPiece->get_partial_effective_parameters().get_effective_length(), 1e-12));
    CHECK_THAT(hPiece->get_partial_effective_parameters().get_effective_area(),
               Catch::Matchers::WithinRel(drumPiece->get_partial_effective_parameters().get_effective_area(), 1e-12));

    // Door 1: a Core built from the shape. The type cascade must see DRUM -> OPEN_SHAPE.
    auto material = OpenMagnetics::find_core_material_by_name("3C95");
    Core drumCore(drumShape, material);
    Core hCore(hShape, material);
    CHECK(hCore.get_functional_description().get_type() == CoreType::OPEN_SHAPE);
    CHECK(hCore.get_shape_family() == CoreShapeFamily::DRUM);
    drumCore.process_data();
    hCore.process_data();
    auto drumEffective = drumCore.get_processed_description()->get_effective_parameters();
    auto hEffective = hCore.get_processed_description()->get_effective_parameters();
    CHECK_THAT(hEffective.get_effective_length(), Catch::Matchers::WithinRel(drumEffective.get_effective_length(), 1e-12));
    CHECK_THAT(hEffective.get_effective_area(), Catch::Matchers::WithinRel(drumEffective.get_effective_area(), 1e-12));
    CHECK_THAT(hEffective.get_effective_volume(), Catch::Matchers::WithinRel(drumEffective.get_effective_volume(), 1e-12));

    // Door 2: an inline MAS json shape with family "h". The family the engine reports, and so the
    // one MagnetizingInductance routes its open-core model on, is the drum's.
    json coreJson;
    coreJson["name"] = "H core json";
    coreJson["functionalDescription"]["type"] = "openShape";
    coreJson["functionalDescription"]["material"] = "3C95";
    coreJson["functionalDescription"]["numberStacks"] = 1;
    coreJson["functionalDescription"]["gapping"] = json::array();
    coreJson["functionalDescription"]["shape"] = json(hShape);
    REQUIRE(coreJson["functionalDescription"]["shape"]["family"] == "h");
    Core jsonCore(coreJson);
    CHECK(jsonCore.get_shape_family() == CoreShapeFamily::DRUM);
    CHECK_THAT(jsonCore.get_processed_description()->get_effective_parameters().get_effective_length(),
               Catch::Matchers::WithinRel(drumEffective.get_effective_length(), 1e-12));
}


// Slab cores DS/HS/RS (ABT #263) against the vendor's own magnetic data: Magnetics 2022 Ferrite
// Catalog p.57, le (mm), Ae (mm^2), Ve (mm^3) per SET. The model's accuracy is what the owner
// accepted for this family (~15-20%, 2026-09-23), NOT a precise fit -- see CorePieceSlab for why
// (the catalogue gives most slab D/E/F only as a bound). The bands below are that acceptance,
// set just outside the worst shipped row so they do not flap: le is within 7.7% on every row,
// Ae within +23.4% (DS 26/16), Ve within 25.3%; the mean |Ae| error over all rows is 10.5%.
TEST_CASE("Test_Slab_Cores_Match_Catalogue_Within_Accepted_Band", "[core][slab-core]") {
    settings.reset();
    clear_databases();

    struct CatalogueRow {
        std::string name;
        double le;
        double ae;
        double ve;
    };
    const std::vector<CatalogueRow> rows = {
        {"DS 14/08", 22.6, 24.6, 556},   {"HS 14/08", 20.6, 21.0, 433},   {"RS 14/08", 20.2, 23.0, 460},
        {"DS 18/11", 29.1, 40.0, 1167},  {"HS 18/11", 28.7, 37.2, 1070},  {"RS 18/11", 27.2, 40.6, 1110},
        {"RS 23/11", 28.6, 61.0, 1740},  {"RS 23/18", 41.6, 62.2, 2590},
        {"DS 26/16", 38.9, 77.0, 3000},  {"HS 26/16", 39.0, 72.1, 2810},  {"RS 26/16", 38.3, 82.6, 3180},
        {"DS 30/19", 49.5, 120, 5940},   {"HS 30/19", 46.1, 111, 5110},   {"RS 30/19", 45.6, 123, 5610},
        {"DS 36/22", 56.9, 162, 9250},   {"HS 36/22", 57.6, 157, 9030},   {"RS 36/22", 55.4, 179, 9944},
        {"DS 42/29", 76.0, 232, 17600},  {"RS 42/29", 72.3, 244, 17641},
    };

    double sumAbsoluteAreaError = 0;
    for (const auto& row : rows) {
        INFO("slab core " << row.name);
        auto core = OpenMagneticsTesting::get_quick_core(row.name, json::array(), 1, "Dummy");
        REQUIRE(core.get_functional_description().get_type() == CoreType::TWO_PIECE_SET);
        auto effective = core.get_processed_description()->get_effective_parameters();
        double le = effective.get_effective_length() * 1e3;
        double ae = effective.get_effective_area() * 1e6;
        double ve = effective.get_effective_volume() * 1e9;
        INFO("le " << le << " vs " << row.le << ", Ae " << ae << " vs " << row.ae << ", Ve " << ve << " vs " << row.ve);
        CHECK(std::abs(le / row.le - 1) < 0.10);
        CHECK(std::abs(ae / row.ae - 1) < 0.25);
        CHECK(std::abs(ve / row.ve - 1) < 0.30);
        sumAbsoluteAreaError += std::abs(ae / row.ae - 1);
    }
    CHECK(sumAbsoluteAreaError / rows.size() < 0.12);

    // The C++ class against an independent reimplementation of the same model (scipy quad for
    // every integral, run 2026-09-23): DS 14/08 le 21.54 mm / Ae 26.1 mm^2, RS 26/16 le 37.15 /
    // Ae 92.6. A disagreement here is an implementation bug, not model error.
    auto ds = OpenMagneticsTesting::get_quick_core("DS 14/08", json::array(), 1, "Dummy");
    CHECK_THAT(ds.get_processed_description()->get_effective_parameters().get_effective_length() * 1e3,
               Catch::Matchers::WithinRel(21.54, 0.005));
    CHECK_THAT(ds.get_processed_description()->get_effective_parameters().get_effective_area() * 1e6,
               Catch::Matchers::WithinRel(26.1, 0.005));
    auto rs = OpenMagneticsTesting::get_quick_core("RS 26/16", json::array(), 1, "Dummy");
    CHECK_THAT(rs.get_processed_description()->get_effective_parameters().get_effective_length() * 1e3,
               Catch::Matchers::WithinRel(37.15, 0.005));
    CHECK_THAT(rs.get_processed_description()->get_effective_parameters().get_effective_area() * 1e6,
               Catch::Matchers::WithinRel(92.6, 0.005));

    // DS/HS 23/11 and 23/18 are deliberately NOT in MAS: their catalogue Amin sits far below the
    // post their own drawing gives, so the drawing and the data describe different parts.
    for (auto name : {"DS 23/11", "HS 23/11", "DS 23/18", "HS 23/18"}) {
        INFO("must not be catalogued: " << name);
        CHECK_THROWS(OpenMagnetics::find_core_shape_by_name(name));
    }
}

// The slab geometry refuses outlines that cannot exist rather than computing a number for them.
TEST_CASE("Test_Slab_Core_Rejects_Impossible_Geometry", "[core][slab-core]") {
    settings.reset();
    auto build = [](std::map<std::string, Dimension> dimensions) {
        CoreShape shape;
        shape.set_family(CoreShapeFamily::DS);
        shape.set_name("slab bad shape");
        shape.set_type(FunctionalDescriptionType::CUSTOM);
        shape.set_dimensions(dimensions);
        return CorePiece::factory(shape);
    };
    std::map<std::string, Dimension> good = {{"A", 0.014}, {"B", 0.00415}, {"C", 0.0094},
                                             {"D", 0.0029}, {"E", 0.0118}, {"F", 0.0059}};
    CHECK_NOTHROW(build(good));
    auto flatsThroughPost = good;
    flatsThroughPost["C"] = 0.005;
    CHECK_THROWS(build(flatsThroughPost));
    auto windowTallerThanHalf = good;
    windowTallerThanHalf["D"] = 0.005;
    CHECK_THROWS(build(windowTallerThanHalf));
    auto missingFlats = good;
    missingFlats.erase("C");
    CHECK_THROWS(build(missingFlats));
    auto boreWiderThanPost = good;
    boreWiderThanPost["H"] = 0.006;
    CHECK_THROWS(build(boreWiderThanPost));
}


// ABT #1950: RM type 1 (RM 6-S family) back plate. The V-notch angle phi of IEC 60205:2016 5.7 Type 1
// was hardcoded to 90 deg, which put the notch apex 0.5 mm from the centre and gave A_e 12-20 % low
// (A_e < A_min on RM 6LP and RM 6/ILP). phi now follows from C, G, J (IEC 62317-4 Figure 1, Typ 1).
// Two references, per SET:
//  * TDK rm_6.pdf (3/23): B65807 p.3 with / without centre hole (RM 6-S / RM 6/I), B65807P p.11 (RM 6LP).
//    TDK's own RM 6 sits 3.3-4.2 % above the IEC 62317-4 table in A_e. On the type-3 sizes, where MKF
//    reproduces the IEC table to 1.3 %, TDK and IEC differ by up to 1.8 % le, 1.7 % A_e and 2.3 % V_e,
//    with two outliers (RM 14/I A_e +5.8 %, RM 4/I A_e -7.1 %). Bands: 3 % le, 6 % A_e and V_e.
//  * IEC 62317-4:2005 Tables 3 and 4, computed by the same IEC 60205 method. MKF reproduces the type-3
//    rows to 1.3 % in C1 (RM 4/ILP), so the band is 2 %.
// The pre-fix model fails both: A_e -12..-20 % against TDK and -9..-16 % against IEC.
TEST_CASE("Test_Rm_Type1_Effective_Parameters_Match_Tdk_And_Iec", "[constructive-model][core][effective-parameters][abt-1950]") {
    settings.reset();
    clear_databases();
    struct Row {
        std::string name;
        double le, ae, ve;  // mm, mm^2, mm^3 per set
        double tolLe, tolAe, tolVe;
        std::string source;
    };
    const std::vector<Row> rows = {
        {"RM 6LP", 21.8, 37.5, 820, 0.03, 0.06, 0.06, "TDK B65807P"},
        {"RM 6/I", 28.6, 36.6, 1050, 0.03, 0.06, 0.06, "TDK B65807 without centre hole"},
        {"RM 6-S", 26.9, 31.3, 840, 0.03, 0.06, 0.06, "TDK B65807 with centre hole"},
        {"RM 6-S", 27.2, 30.3, 830, 0.02, 0.02, 0.02, "IEC 62317-4 Table 3"},
        {"RM 6/I", 28.9, 35.4, 1020, 0.02, 0.02, 0.02, "IEC 62317-4 Table 3"},
        {"RM 6/9", 20.7, 31.6, 655, 0.02, 0.02, 0.02, "IEC 62317-4 Table 4"},
        {"RM 6/ILP", 22.0, 36.0, 791, 0.02, 0.02, 0.02, "IEC 62317-4 Table 4"},
    };
    for (const auto& row : rows) {
        INFO(row.name << " vs " << row.source);
        auto core = OpenMagneticsTesting::get_quick_core(row.name, json::array(), 1, "Dummy");
        REQUIRE(core.get_shape_family() == CoreShapeFamily::RM);
        auto effective = core.get_processed_description()->get_effective_parameters();
        double le = effective.get_effective_length() * 1e3;
        double ae = effective.get_effective_area() * 1e6;
        double ve = effective.get_effective_volume() * 1e9;
        INFO("le " << le << " vs " << row.le << ", Ae " << ae << " vs " << row.ae << ", Ve " << ve << " vs " << row.ve
             << ", Amin " << effective.get_minimum_area() * 1e6);
        CHECK_THAT(le, Catch::Matchers::WithinRel(row.le, row.tolLe));
        CHECK_THAT(ae, Catch::Matchers::WithinRel(row.ae, row.tolAe));
        CHECK_THAT(ve, Catch::Matchers::WithinRel(row.ve, row.tolVe));
        CHECK(effective.get_minimum_area() <= effective.get_effective_area());
    }
}

// ABT #1950: RM type 2 (RM 7 family) back plate. IEC 60205:2016 5.7 Type 2 needs the slot-bottom width b and
// the wall angle phi, which were hardcoded to 0 and 90 deg. They now follow from C, F, G, J (IEC 62317-4
// Figure 1, Typ 2: slot-bottom corners on the centre-post circle F, walls to the leg tips). C = F in the
// tables, so b = 0 and phi = 102.8 deg.
//  * IEC 62317-4:2005 Tables 3 and 4 pin le, A_e and V_e at 5 %, not the 2 % of type 1. The figure draws a flat
//    slot bottom about 0.27 F wide that C = F cannot reproduce, and the tables themselves need phi ~131 deg
//    (b ~0.9 mm), which no straight-wall construction from the tabulated dimensions gives. The derived geometry
//    lands 2.3-4.7 % low in A_e, 2.0-3.7 % high in le and within 2.5 % in V_e (Alf approved 5 % for type 2).
//    The old b = 0, phi = 90 deg is 4.7-8.7 % low in A_e and fails RM 7/I, RM 7/10 and RM 7/ILP.
//  * TDK rm_7.pdf (Feb 2024) p.3 with / without centre hole (RM 7 / RM 7/I), LP p.8 (RM 7/ILP, RM 7LP) pins
//    A_e only, at the type-1 band (6 %, reasons above that test): +1.2, +4.2, +0.1, +0.6 %. TDK's le and V_e are
//    not pinned: le is +3.0 / +4.7 / +4.3 / +4.1 % and V_e +4.3 / +8.9 / +4.9 / +5.2 % against TDK, and le was
//    already +3.4 / +4.6 / +4.1 / +3.9 % before this change (the slot geometry hardly moves le). The IEC rows
//    above carry the le and V_e pins.
TEST_CASE("Test_Rm_Type2_Effective_Parameters_Match_Tdk_And_Iec", "[constructive-model][core][effective-parameters][abt-1950]") {
    settings.reset();
    clear_databases();
    struct Row {
        std::string name;
        std::optional<double> le, ve;  // mm, mm^3 per set; empty = not pinned against this source
        double ae;                     // mm^2 per set
        double tolerance;
        std::string source;
    };
    const std::vector<Row> rows = {
        {"RM 7", std::nullopt, std::nullopt, 40.0, 0.06, "TDK rm_7 p.3 with centre hole"},
        {"RM 7/I", std::nullopt, std::nullopt, 43.0, 0.06, "TDK rm_7 p.3 without centre hole"},
        {"RM 7/ILP", std::nullopt, std::nullopt, 45.3, 0.06, "TDK rm_7 LP p.8"},
        {"RM 7LP", std::nullopt, std::nullopt, 45.3, 0.06, "TDK rm_7 LP p.8"},
        {"RM 7", 29.8, 1240, 41.4, 0.05, "IEC 62317-4 Table 3"},
        {"RM 7/I", 31.2, 1450, 46.4, 0.05, "IEC 62317-4 Table 3"},
        {"RM 7/10", 22.8, 987, 43.2, 0.05, "IEC 62317-4 Table 4"},
        {"RM 7/ILP", 23.9, 1140, 47.6, 0.05, "IEC 62317-4 Table 4"},
    };
    for (const auto& row : rows) {
        INFO(row.name << " vs " << row.source);
        auto core = OpenMagneticsTesting::get_quick_core(row.name, json::array(), 1, "Dummy");
        REQUIRE(core.get_shape_family() == CoreShapeFamily::RM);
        REQUIRE(std::get<CoreShape>(core.get_functional_description().get_shape()).get_family_subtype().value() == "2");
        auto effective = core.get_processed_description()->get_effective_parameters();
        double le = effective.get_effective_length() * 1e3;
        double ae = effective.get_effective_area() * 1e6;
        double ve = effective.get_effective_volume() * 1e9;
        INFO("le " << le << ", Ae " << ae << " vs " << row.ae << ", Ve " << ve << ", Amin " << effective.get_minimum_area() * 1e6);
        CHECK_THAT(ae, Catch::Matchers::WithinRel(row.ae, row.tolerance));
        if (row.le) {
            CHECK_THAT(le, Catch::Matchers::WithinRel(*row.le, row.tolerance));
        }
        if (row.ve) {
            CHECK_THAT(ve, Catch::Matchers::WithinRel(*row.ve, row.tolerance));
        }
        CHECK(effective.get_minimum_area() <= effective.get_effective_area());
    }
}

// ABT #1950: an RM type 2 shape whose centre post F is narrower than the slot-bottom distance C has no slot
// bottom on the post, so b = sqrt(F^2 - C^2) does not exist; it throws instead of guessing b.
TEST_CASE("Test_Rm_Type2_Slot_Bottom_Outside_Centre_Post_Throws", "[constructive-model][core][effective-parameters][abt-1950]") {
    settings.reset();
    clear_databases();
    auto shape = OpenMagnetics::find_core_shape_by_name("RM 7");
    REQUIRE(shape.get_family_subtype().value() == "2");
    CHECK_NOTHROW(CorePiece::factory(shape));
    auto dimensions = shape.get_dimensions().value();
    dimensions["C"] = 0.0080;  // F stays 6.95-7.25 mm
    shape.set_dimensions(dimensions);
    CHECK_THROWS_WITH(CorePiece::factory(shape), Catch::Matchers::ContainsSubstring("slot-bottom corners cannot lie on the centre post"));
}

// ABT #1950: an RM piece whose computed A_e falls below its A_min throws instead of returning it.
// RM 6LP with its back plate thinned from 2.1 to 1.2 mm (D 2.35 -> 3.29 mm, same B): A_e 25.8 mm^2 < A_min 27.1 mm^2.
TEST_CASE("Test_Rm_Effective_Area_Below_Minimum_Area_Throws", "[constructive-model][core][effective-parameters][abt-1950]") {
    settings.reset();
    clear_databases();
    auto shape = OpenMagnetics::find_core_shape_by_name("RM 6LP");
    REQUIRE(shape.get_family_subtype().value() == "1");
    CHECK_NOTHROW(CorePiece::factory(shape));
    auto dimensions = shape.get_dimensions().value();
    dimensions["D"] = 0.00329;
    shape.set_dimensions(dimensions);
    CHECK_THROWS_WITH(CorePiece::factory(shape), Catch::Matchers::ContainsSubstring("exceeds effective area"));
}

TEST_CASE("Test_Core_Coating_Thickness_Is_A_Dimension_With_Tolerance", "[constructive-model][core][coating]") {
    // MAS core/coating.thickness is a dimensionWithTolerance. Sources bound it rather than state a
    // nominal (ACME epoxy: "0.6 mm max"; Easy Magnet LoPs: a minimum per ring size), and an explicit
    // 0 records a ring checked and found bare.
    auto makeCore = [](json thickness) {
        json coreJson;
        coreJson["name"] = "coating_range";
        coreJson["functionalDescription"]["type"] = "toroidal";
        coreJson["functionalDescription"]["material"] = "N97";
        coreJson["functionalDescription"]["shape"] = "T 40/24/16";
        coreJson["functionalDescription"]["gapping"] = json::array();
        coreJson["functionalDescription"]["numberStacks"] = 1;
        coreJson["functionalDescription"]["coating"] = {{"type", "epoxy"}, {"thickness", thickness}};
        return Core(coreJson, true);
    };

    SECTION("a maximum-only thickness resolves to that maximum") {
        Core core = makeCore({{"maximum", 0.0006}});
        REQUIRE_THAT(core.get_coating_thickness(), Catch::Matchers::WithinAbs(0.0006, 1e-12));
        REQUIRE_THAT(core.get_coating_thickness(DimensionalValues::MAXIMUM), Catch::Matchers::WithinAbs(0.0006, 1e-12));
    }
    SECTION("a range resolves to its midpoint, and each bound on request") {
        Core core = makeCore({{"minimum", 0.0001}, {"maximum", 0.0006}});
        REQUIRE_THAT(core.get_coating_thickness(), Catch::Matchers::WithinAbs(0.00035, 1e-12));
        REQUIRE_THAT(core.get_coating_thickness(DimensionalValues::MINIMUM), Catch::Matchers::WithinAbs(0.0001, 1e-12));
        REQUIRE_THAT(core.get_coating_thickness(DimensionalValues::MAXIMUM), Catch::Matchers::WithinAbs(0.0006, 1e-12));
    }
    SECTION("an explicit 0 is a bare toroid, NOT the undeclared-toroid default") {
        Core core = makeCore({{"nominal", 0.0}});
        REQUIRE(core.get_coating_thickness() == 0.0);
    }
    SECTION("a negative thickness throws") {
        // Processing already reads the thickness (the coated bore), so construction throws.
        REQUIRE_THROWS_AS(makeCore({{"nominal", -0.0001}}), InvalidInputException);
    }
}

// ABT #1565: Core::get_mass() returned NaN for a material with no density, and every caller had to
// remember to check. It throws INVALID_CORE_MATERIAL_DATA naming the material.
TEST_CASE("Test_Core_Mass_Throws_For_A_Material_Without_Density", "[constructive-model][core][abt-1565]") {
    // 75-Series 60 was this example until its density was sourced (MAS 787c67b); 75-Series 26 has none (Alf, 2026-10-27).
    auto noDensity = OpenMagneticsTesting::get_quick_core("E 42/21/20", json::parse("[]"), 1, "75-Series 26");
    REQUIRE(!noDensity.resolve_material().get_density());
    try {
        noDensity.get_mass();
        FAIL("get_mass() returned for a material with no density");
    }
    catch (const InvalidInputException& e) {
        CHECK(e.code() == ErrorCode::INVALID_CORE_MATERIAL_DATA);
        CHECK(std::string(e.what()).find("75-Series 26") != std::string::npos);
    }

    auto withDensity = OpenMagneticsTesting::get_quick_core("E 42/21/20", json::parse("[]"), 1, "N87");
    REQUIRE(withDensity.get_mass() > 0);
}

// ABT #784: a shape record missing a required dimension read it as 0 and computed a plausible,
// wrong geometry. RM now names the missing key. H (the centre hole) stays optional: RM 7LP has
// none, which is correct ("without center hole"). C is required by every type: type 2 builds its
// slot bottom and wall angle from it (ABT #1950).
TEST_CASE("Test_Rm_Shape_Missing_Required_Dimension_Throws", "[constructive-model][core][core-piece][abt-784]") {
    auto withoutJ = find_core_shape_by_name("RM 8");
    REQUIRE(withoutJ.get_family_subtype().value() == "3");
    auto dimensions = withoutJ.get_dimensions().value();
    REQUIRE(dimensions.erase("J") == 1);
    withoutJ.set_dimensions(dimensions);
    REQUIRE_THROWS_AS(CorePiece::factory(withoutJ), InvalidInputException);

    auto withoutC = find_core_shape_by_name("RM 8");
    dimensions = withoutC.get_dimensions().value();
    REQUIRE(dimensions.erase("C") == 1);
    withoutC.set_dimensions(dimensions);
    REQUIRE_THROWS_AS(CorePiece::factory(withoutC), InvalidInputException);

    auto unknownType = find_core_shape_by_name("RM 8");
    unknownType.set_family_subtype("5");
    REQUIRE_THROWS_AS(CorePiece::factory(unknownType), InvalidInputException);

    auto withoutHole = find_core_shape_by_name("RM 7LP");
    REQUIRE(!withoutHole.get_dimensions().value().contains("H"));
    REQUIRE_NOTHROW(CorePiece::factory(withoutHole));
    auto typeTwoWithoutC = withoutHole;
    dimensions = typeTwoWithoutC.get_dimensions().value();
    REQUIRE(dimensions.erase("C") == 1);
    typeTwoWithoutC.set_dimensions(dimensions);
    REQUIRE_THROWS_AS(CorePiece::factory(typeTwoWithoutC), InvalidInputException);
}

// GitHub MKF #62: PM, P and UR pieces read familySubtype without checking it, so a hand-built shape
// without one crashed the host process (SIGSEGV) instead of throwing.
TEST_CASE("Test_Shape_Without_Family_Subtype_Throws", "[constructive-model][core][core-piece]") {
    for (const std::string name : {"PM 50/39", "P 14/8", "UR 59/36/17"}) {
        CAPTURE(name);
        auto shape = find_core_shape_by_name(name);
        REQUIRE(shape.get_family_subtype());
        REQUIRE_NOTHROW(CorePiece::factory(shape));
        shape.set_family_subtype(std::nullopt);
        try {
            CorePiece::factory(shape);
            FAIL("CorePiece::factory accepted a shape without familySubtype");
        }
        catch (const InvalidInputException& e) {
            CHECK(e.code() == ErrorCode::INVALID_CORE_DATA);
        }
    }
}

// ABT #2372 (web report #193): an EI saved as twoPieceSet was processed as a mirrored E+E — le
// 21.74 mm instead of 10.87 mm, twice the volume and the window — because Core(json) kept whatever
// type it was given. The family decides the type, through one rule, and a contradiction is refused.
namespace TestCoreTypeFollowsFamily {
json ei_core_json(const std::string& type) {
    return json::parse(R"({"name":"Custom","functionalDescription":{"type":")" + type + R"(",
        "material":"3C95","gapping":[],"numberStacks":1,
        "shape":{"type":"custom","family":"ei","name":"EI 12.7/3.4/1.25/12.7/2.77/7.11/3.56","magneticCircuit":"open",
            "dimensions":{"A":{"nominal":0.0127},"B":{"nominal":0.0034},"B2":{"nominal":0.00125},
                          "C":{"nominal":0.0127},"D":{"nominal":0.00277},"E":{"nominal":0.00711},
                          "F":{"nominal":0.00356}}}}})");
}

TEST_CASE("Test_Core_Type_For_Shape_Family_Rule", "[constructive-model][core][abt-2372]") {
    CHECK(core_type_for_shape_family(CoreShapeFamily::T) == CoreType::TOROIDAL);
    for (auto family : {CoreShapeFamily::EI, CoreShapeFamily::UI, CoreShapeFamily::PQI, CoreShapeFamily::UT,
                        CoreShapeFamily::DRUM_RING, CoreShapeFamily::DRUM_SEMISHIELDED, CoreShapeFamily::DRUM_PLATE}) {
        CAPTURE(magic_enum::enum_name(family));
        CHECK(core_type_for_shape_family(family) == CoreType::PIECE_AND_PLATE);
    }
    CHECK(core_type_for_shape_family(CoreShapeFamily::DRUM) == CoreType::OPEN_SHAPE);
    CHECK(core_type_for_shape_family(CoreShapeFamily::H) == CoreType::OPEN_SHAPE);
    CHECK(core_type_for_shape_family(CoreShapeFamily::ROD) == CoreType::OPEN_SHAPE);
    CHECK(core_type_for_shape_family(CoreShapeFamily::MOLDED) == CoreType::CLOSED_SHAPE);
    for (auto family : {CoreShapeFamily::E, CoreShapeFamily::U, CoreShapeFamily::PQ, CoreShapeFamily::ETD,
                        CoreShapeFamily::PLANAR_E, CoreShapeFamily::RM}) {
        CAPTURE(magic_enum::enum_name(family));
        CHECK(core_type_for_shape_family(family) == CoreType::TWO_PIECE_SET);
    }
    // The shape constructor and create_quick_core use the same rule.
    CHECK(Core(find_core_shape_by_name("UT 20")).get_type() == CoreType::PIECE_AND_PLATE);
    CHECK(Core::create_quick_core("E 25/13/7", "Dummy").get_type() == CoreType::TWO_PIECE_SET);
}

TEST_CASE("Test_Core_Json_Type_Contradicting_Family_Throws", "[constructive-model][core][abt-2372]") {
    settings.reset();
    clear_databases();

    Core eiCore(ei_core_json("pieceAndPlate"));
    CHECK_THAT(eiCore.get_effective_length(), Catch::Matchers::WithinRel(10.87e-3, 0.01));

    // Report #193's core: refused by name of family and types, not mirrored into le 21.74 mm.
    REQUIRE_THROWS_MATCHES(Core(ei_core_json("twoPieceSet")), InvalidInputException,
                           Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("'twoPieceSet'") &&
                                                           Catch::Matchers::ContainsSubstring("'ei'") &&
                                                           Catch::Matchers::ContainsSubstring("'pieceAndPlate'")));
    // Also when it arrives unprocessed (a Magnetic's core, json -> Core conversion).
    REQUIRE_THROWS_AS(Core(ei_core_json("twoPieceSet"), false, false, false), InvalidInputException);
    REQUIRE_THROWS_AS(ei_core_json("toroidal").get<Core>(), InvalidInputException);

    // A shape given by name is checked once process_data has looked it up.
    json byName = json::parse(R"({"name":"by name","functionalDescription":{"type":"twoPieceSet",
        "material":"3C95","gapping":[],"numberStacks":1,"shape":"UT 20"}})");
    REQUIRE_THROWS_AS(Core(byName), InvalidInputException);
    byName["functionalDescription"]["type"] = "pieceAndPlate";
    REQUIRE_NOTHROW(Core(byName));

    // A core whose type is changed after parsing is refused by process_data too.
    Core retyped(ei_core_json("pieceAndPlate"), false, false, false);
    retyped.set_type(CoreType::TWO_PIECE_SET);
    REQUIRE_THROWS_AS(retyped.process_data(), InvalidInputException);
    settings.reset();
}
} // namespace TestCoreTypeFollowsFamily

// ABT #2372 (Alf, 2026-11-13): a piece-and-plate core has no mating plane between two halves. Its
// ground gap is ground off the E centre-leg tip, against the I bar, and its residual gaps are the
// leg-tip joints with the bar: at the plate end of the column, with no core between gap and plate
// (distance to the closest normal surface 0). Geometry, machining and the gap agree on it.
namespace TestPieceAndPlateGapAtPlate {
const std::string eiShape = "EI 12.7/3.4/1.25/12.7/2.77/7.11/3.56";
const double D = 0.00277;
const double gapLength = 50e-6;

Core ei_gapped_core() {
    json gapping = json::array();
    gapping.push_back({{"type", "subtractive"}, {"length", gapLength}});
    gapping.push_back({{"type", "residual"}, {"length", 5e-6}});
    gapping.push_back({{"type", "residual"}, {"length", 5e-6}});
    json coreJson;
    coreJson["name"] = "EI gapped";
    coreJson["functionalDescription"] = {{"type", "pieceAndPlate"}, {"material", "3C95"}, {"shape", eiShape},
                                         {"gapping", gapping}, {"numberStacks", 1}};
    return Core(coreJson);
}

TEST_CASE("Test_Piece_And_Plate_Ground_Gap_Sits_At_The_Leg_Tip", "[constructive-model][core][gapping][abt-2372]") {
    settings.reset();
    auto core = ei_gapped_core();
    auto gapping = core.get_functional_description().get_gapping();
    REQUIRE(gapping.size() == 3);
    REQUIRE(gapping[0].get_type() == GapType::SUBTRACTIVE);
    // Centre leg spans -D/2..+D/2 in the processed frame; the gap fills its top L, against the plate.
    CHECK_THAT(gapping[0].get_coordinates().value()[1], Catch::Matchers::WithinAbs(D / 2 - gapLength / 2, 1e-9));
    CHECK(gapping[0].get_distance_closest_normal_surface().value() == 0);
    CHECK_THAT(gapping[0].get_section_dimensions().value()[0], Catch::Matchers::WithinAbs(0.00356, 1e-9));
    for (size_t i = 1; i < 3; ++i) {
        CHECK(gapping[i].get_type() == GapType::RESIDUAL);
        CHECK_THAT(gapping[i].get_coordinates().value()[1], Catch::Matchers::WithinAbs(D / 2 - 5e-6 / 2, 1e-9));
        CHECK(gapping[i].get_distance_closest_normal_surface().value() == 0);
    }

    // The E is placed with its leg tips (its own y = 0) at +D/2, the plate's face there too, and the
    // ground gap is cut from -L to 0 of the E's own frame.
    auto geometricalDescription = core.get_geometrical_description().value();
    REQUIRE(geometricalDescription.size() == 2);
    REQUIRE(geometricalDescription[0].get_type() == CoreGeometricalDescriptionElementType::HALF_SET);
    REQUIRE(geometricalDescription[1].get_type() == CoreGeometricalDescriptionElementType::PLATE);
    CHECK_THAT(geometricalDescription[0].get_coordinates()[1], Catch::Matchers::WithinAbs(D / 2, 1e-9));
    CHECK_THAT(geometricalDescription[1].get_coordinates()[1], Catch::Matchers::WithinAbs(D / 2, 1e-9));
    auto machining = geometricalDescription[0].get_machining().value();
    REQUIRE(machining.size() == 1);
    CHECK_THAT(machining[0].get_coordinates()[1], Catch::Matchers::WithinAbs(-gapLength / 2, 1e-9));
    CHECK_THAT(machining[0].get_length(), Catch::Matchers::WithinAbs(gapLength, 1e-12));
    CHECK_FALSE(geometricalDescription[1].get_machining());
    settings.reset();
}

TEST_CASE("Test_Two_Piece_Set_Ground_Gap_Unchanged_By_The_Plate_Rule", "[constructive-model][core][gapping][abt-2372]") {
    settings.reset();
    // Pinned from MKF before ABT #2372: a two-piece set's ground gap opens off the mating plane.
    auto core = OpenMagneticsTesting::get_quick_core("E 42/21/20", OpenMagneticsTesting::get_ground_gap(0.001), 1, "3C95");
    auto gapping = core.get_functional_description().get_gapping();
    REQUIRE(gapping.size() == 3);
    CHECK_THAT(gapping[0].get_coordinates().value()[1], Catch::Matchers::WithinAbs(0.0005, 1e-9));
    double columnHeight = core.get_processed_description()->get_columns()[0].get_height();
    CHECK_THAT(gapping[0].get_distance_closest_normal_surface().value(), Catch::Matchers::WithinAbs(columnHeight / 2 - 0.0005, 1e-9));
    CHECK_THAT(gapping[1].get_coordinates().value()[1], Catch::Matchers::WithinAbs(0, 1e-12));
    auto geometricalDescription = core.get_geometrical_description().value();
    CHECK(geometricalDescription[0].get_coordinates()[1] == 0);
    settings.reset();
}

TEST_CASE("Test_Piece_And_Plate_Gap_Reluctance_Zhang_Finite", "[physical-model][reluctance][abt-2372]") {
    settings.reset();
    auto core = ei_gapped_core();
    auto gap = core.get_functional_description().get_gapping()[0];
    auto model = ReluctanceModel::factory(ReluctanceModels::ZHANG);
    auto result = model->get_gap_reluctance(gap, OpenMagnetics::Defaults().gapReluctanceEnergyFluxDensity);
    double internal = gapLength / (Constants().vacuumPermeability * gap.get_area().value());
    CHECK(std::isfinite(result.get_reluctance()));
    CHECK(result.get_reluctance() > 0);
    // With no core between the gap and the plate Zhang's fringing path has no length: R = l/(mu0 A).
    CHECK_THAT(result.get_reluctance(), Catch::Matchers::WithinRel(internal, 1e-9));
    settings.reset();
}

TEST_CASE("Test_Piece_And_Plate_Gap_Reluctance_Models_Invalid_Against_A_Plate_Throw", "[physical-model][reluctance][abt-2372]") {
    settings.reset();
    auto core = ei_gapped_core();
    auto gap = core.get_functional_description().get_gapping()[0];
    for (auto [modelName, label] : std::vector<std::pair<ReluctanceModels, std::string>>{
             {ReluctanceModels::MUEHLETHALER, "Muehlethaler"}, {ReluctanceModels::STENGLEIN, "Stenglein"},
             {ReluctanceModels::PARTRIDGE, "Partridge"}, {ReluctanceModels::BALAKRISHNAN, "Balakrishnan"}}) {
        CAPTURE(label);
        auto model = ReluctanceModel::factory(modelName);
        REQUIRE_THROWS_MATCHES(model->get_gap_reluctance(gap, OpenMagnetics::Defaults().gapReluctanceEnergyFluxDensity),
                               InvalidInputException,
                               Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring(
                                   label + " is not valid for a gap against a plate (zero distance to the closest normal surface)")));
    }
    settings.reset();
}

TEST_CASE("Test_Painter_Piece_And_Plate_Draws_Piece_And_Plate", "[support][painter][abt-2372]" "[smoke-test]") {
    settings.reset();
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic(eiShape, OpenMagneticsTesting::get_ground_gap(gapLength), {10}, 1, "3C95");
    REQUIRE(magnetic.get_core().get_functional_description().get_type() == CoreType::PIECE_AND_PLATE);
    auto outFile = std::filesystem::path{std::source_location::current().file_name()}.parent_path().append("..").append("output").append("Test_Painter_Piece_And_Plate_EI.svg");
    std::filesystem::remove(outFile);
    Painter painter(outFile);
    painter.paint_core(magnetic);
    auto svg = painter.export_svg();
    // Right-half view: the E piece and the plate, two ferrite polygons; a mirrored two-piece set
    // would be a top and a bottom half with no bar.
    size_t polygons = 0;
    for (size_t position = svg.find("<polygon"); position != std::string::npos; position = svg.find("<polygon", position + 1)) {
        ++polygons;
    }
    CHECK(polygons == 2);
    // The plate spans D/2..D/2 + B2 and the E's back sits at D/2 - B: the drawing is B + B2 tall
    // and A/2 wide (right half), not the 2 B of a mirrored E + E. Read from the polygons' points.
    double minX = std::numeric_limits<double>::max(), maxX = std::numeric_limits<double>::lowest();
    double minY = minX, maxY = maxX;
    std::vector<std::vector<std::pair<double, double>>> polygonPoints;
    for (size_t position = svg.find("points=\""); position != std::string::npos; position = svg.find("points=\"", position + 1)) {
        std::string points = svg.substr(position + 8, svg.find('"', position + 8) - position - 8);
        std::replace(points.begin(), points.end(), ',', ' ');
        std::stringstream stream(points);
        double px, py;
        polygonPoints.push_back({});
        while (stream >> px >> py) {
            polygonPoints.back().push_back({px, py});
            minX = std::min(minX, px); maxX = std::max(maxX, px);
            minY = std::min(minY, py); maxY = std::max(maxY, py);
        }
    }
    double scale = (maxX - minX) / (0.0127 / 2);
    CHECK_THAT((maxY - minY) / scale, Catch::Matchers::WithinRel(0.0034 + 0.00125, 0.01));
    // One of the two is the plate: a full-width rectangle B2 thick.
    bool plateFound = false;
    for (auto& polygon : polygonPoints) {
        if (polygon.size() != 4) {
            continue;
        }
        double low = std::numeric_limits<double>::max(), high = std::numeric_limits<double>::lowest();
        for (auto& [px, py] : polygon) {
            low = std::min(low, py); high = std::max(high, py);
        }
        if (std::abs((high - low) / scale - 0.00125) < 0.00125 * 0.01) {
            plateFound = true;
        }
    }
    CHECK(plateFound);
    settings.reset();
}
} // namespace TestPieceAndPlateGapAtPlate

// ABT #1527: a processed gapping read back from its own JSON must give the same core. A single ground gap is placed
// in one half (y = +length/2) with the validated clearance columnHeight/2 - length/2; reading those coordinates back
// measured the clearance from the gap's centre instead (length/2 less), so the inductance of a gap MKF had solved for
// changed when the gapping went through JSON: 2x on a 45 mm gap in an E 100/60/21.
TEST_CASE("Core_Ground_Gap_Processing_Is_Idempotent_Through_Json", "[constructive-model][core][gap]") {
    for (double gapLength : {0.0005, 0.01551, 0.04526}) {
        CAPTURE(gapLength);
        json coreJson = {{"name", "ground gap round trip"},
                         {"functionalDescription",
                          {{"type", "two-piece set"}, {"shape", "E 100/60/21"}, {"material", "N87"}, {"numberStacks", 1},
                           {"gapping", json::array({{{"type", "subtractive"}, {"length", gapLength}},
                                                    {{"type", "residual"}, {"length", 5e-6}},
                                                    {{"type", "residual"}, {"length", 5e-6}}})}}}};
        Core placed(coreJson, true);
        json writtenBack;
        to_json(writtenBack, placed);
        Core reread(json{{"name", "ground gap round trip"}, {"functionalDescription", writtenBack["functionalDescription"]}}, true);

        const auto first = placed.get_functional_description().get_gapping();
        const auto second = reread.get_functional_description().get_gapping();
        REQUIRE(first.size() == second.size());
        // The premise: the gap carries the one-half placement into the JSON.
        REQUIRE_THAT((*first[0].get_coordinates())[1], Catch::Matchers::WithinAbs(gapLength / 2, 1e-9));
        for (size_t i = 0; i < first.size(); ++i) {
            CAPTURE(i);
            CHECK_THAT(*second[i].get_distance_closest_normal_surface(),
                       Catch::Matchers::WithinAbs(*first[i].get_distance_closest_normal_surface(), 1e-9));
        }
        auto model = ReluctanceModel::factory(ReluctanceModels::ZHANG);
        const double placedReluctance = model->get_core_reluctance(placed, 2000.0).get_core_reluctance();
        const double rereadReluctance = model->get_core_reluctance(reread, 2000.0).get_core_reluctance();
        CHECK_THAT(rereadReluctance, Catch::Matchers::WithinRel(placedReluctance, 1e-9));
    }
}
