// A layer's or section's parallelsProportion is each parallel's share of its own turns: a whole number
// of turns over the parallel's turns, between 0 and 1, and the shares of one parallel add up to 1.

#include "constructive_models/Magnetic.h"
#include "support/Settings.h"
#include "support/Utils.h"
#include "json.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <map>
#include <string>
#include <vector>

using json = nlohmann::json;
using namespace MAS;
using namespace OpenMagnetics;

namespace {

// Every partial winding of every conduction layer and section: proportions >= 0, each a whole number of
// turns, and each parallel's shares over the layers (and over the sections) adding up to 1.
void check_parallels_proportions(OpenMagnetics::Coil& coil) {
    std::map<std::string, size_t> windingIndexByName;
    const auto windings = coil.get_functional_description();
    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        windingIndexByName[windings[windingIndex].get_name()] = windingIndex;
    }
    auto check = [&](const std::vector<PartialWinding>& partialWindings, std::vector<std::vector<double>>& sums, const std::string& where) {
        for (const auto& partialWinding : partialWindings) {
            const size_t windingIndex = windingIndexByName.at(partialWinding.get_winding());
            const auto proportions = partialWinding.get_parallels_proportion();
            REQUIRE(proportions.size() == size_t(windings[windingIndex].get_number_parallels()));
            const double turns = double(windings[windingIndex].get_number_turns());
            for (size_t parallel = 0; parallel < proportions.size(); ++parallel) {
                CAPTURE(where, partialWinding.get_winding(), parallel, proportions[parallel]);
                CHECK(proportions[parallel] >= 0);
                CHECK(!std::signbit(proportions[parallel]));
                CHECK(proportions[parallel] <= 1);
                CHECK_THAT(proportions[parallel] * turns, Catch::Matchers::WithinAbs(std::round(proportions[parallel] * turns), 1e-9));
                sums[windingIndex][parallel] += proportions[parallel];
            }
        }
    };
    std::vector<std::vector<double>> layerSums, sectionSums;
    for (const auto& winding : windings) {
        layerSums.emplace_back(size_t(winding.get_number_parallels()), 0.0);
        sectionSums.emplace_back(size_t(winding.get_number_parallels()), 0.0);
    }
    REQUIRE(coil.get_layers_description());
    const auto layers = coil.get_layers_description().value();  // by value: the getter returns a temporary
    for (const auto& layer : layers) {
        if (layer.get_type() == ElectricalType::CONDUCTION) {
            check(layer.get_partial_windings(), layerSums, layer.get_name());
        }
    }
    REQUIRE(coil.get_sections_description());
    const auto sections = coil.get_sections_description().value();
    for (const auto& section : sections) {
        if (section.get_type() == ElectricalType::CONDUCTION) {
            check(section.get_partial_windings(), sectionSums, section.get_name());
        }
    }
    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        for (size_t parallel = 0; parallel < layerSums[windingIndex].size(); ++parallel) {
            CAPTURE(windingIndex, parallel);
            CHECK_THAT(layerSums[windingIndex][parallel], Catch::Matchers::WithinAbs(1.0, 1e-12));
            CHECK_THAT(sectionSums[windingIndex][parallel], Catch::Matchers::WithinAbs(1.0, 1e-12));
        }
    }
}

}  // namespace

TEST_CASE("Test_Coil_Parallels_Proportions_Are_Whole_Turn_Shares_Of_A_4_Parallel_Litz_Line_Choke",
          "[constructive-model][coil][winding][parallels-proportion][bug]") {
    // ABT #2574: Henry's line choke (P 120/60, CSC Mega Flux 50, 13 turns of 4 x Litz 30x0.5, one
    // section, MKF's ideal winding with litz deformation, as Henry winds it) came out of
    // magnetic_autocomplete with layer 5's parallel 0 at -1.67e-16: 1 - 4 x 3/13 - 1/13 in floats.
    // The design is Henry's, verbatim.
    settings.set_coil_litz_deformation(true);
    settings.set_coil_use_real_winding_geometry(false);
    settings.set_coil_connect_leads_to_pins(false);
    json design = json::parse(R"({
        "coil": {"bobbin": "Basic",
                 "functionalDescription": [{"isolationSide": "primary", "name": "Primary", "numberParallels": 4, "numberTurns": 13,
                                            "wire": "Litz 30x0.5 - Grade 1 - Single Served"}]},
        "core": {"functionalDescription": {
            "gapping": [{"area": 0.001963495, "coordinates": [0.0, 0.0, 0.0], "distanceClosestNormalSurface": 0.017497500000000003,
                         "distanceClosestParallelSurface": 0.025999999999999995, "length": 5e-06, "sectionDimensions": [0.05, 0.05],
                         "shape": "round", "type": "residual"},
                        {"area": 0.001497163, "coordinates": [0.0555, 0.0, 0.0], "distanceClosestNormalSurface": 0.017497500000000003,
                         "distanceClosestParallelSurface": 0.025999999999999995, "length": 5e-06, "sectionDimensions": [0.009, 0.166351444],
                         "shape": "irregular", "type": "residual"},
                        {"area": 0.001497163, "coordinates": [-0.0555, 0.0, 0.0], "distanceClosestNormalSurface": 0.017497500000000003,
                         "distanceClosestParallelSurface": 0.025999999999999995, "length": 5e-06, "sectionDimensions": [0.009, 0.166351444],
                         "shape": "irregular", "type": "residual"}],
            "material": "CSC Mega Flux 50", "numberStacks": 1, "shape": "P 120/60", "type": "twoPieceSet"}}
    })");
    auto magnetic = magnetic_autocomplete(OpenMagnetics::Magnetic(design));
    auto coil = magnetic.get_coil();
    REQUIRE(coil.get_layers_description());
    // The premise: the winding is split unevenly over several layers, with a last layer that holds
    // none of some parallel (the case whose share came out negative).
    size_t conductionLayers = 0;
    bool aLayerHoldsNoTurnOfAParallel = false;
    const auto layers = coil.get_layers_description().value();
    for (const auto& layer : layers) {
        if (layer.get_type() != ElectricalType::CONDUCTION) continue;
        ++conductionLayers;
        for (double proportion : layer.get_partial_windings()[0].get_parallels_proportion()) {
            aLayerHoldsNoTurnOfAParallel = aLayerHoldsNoTurnOfAParallel || std::fabs(proportion * 13) < 0.5;
        }
    }
    CHECK(conductionLayers == 6);
    CHECK(aLayerHoldsNoTurnOfAParallel);
    check_parallels_proportions(coil);
}
