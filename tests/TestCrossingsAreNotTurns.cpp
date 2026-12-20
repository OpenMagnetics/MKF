// ABT #3574: with real winding geometry a layer of n turns is drawn as its n + 1 crossings of the winding-window plane. The
// field, the losses and the capacitances are those of n turns, averaged over the sections the turns climb through round the
// column (Coil::section_at_azimuth).
#include <fstream>
#include <map>
#include <optional>
#include <functional>
#include <numeric>
#include "physical_models/LeakageInductance.h"
#include "physical_models/StrayCapacitance.h"
#include "physical_models/WindingLosses.h"
#include "constructive_models/Magnetic.h"
#include "processors/Inputs.h"
#include "support/Settings.h"
#include "support/Painter.h"
#include <regex>
#include <set>
#include <source_location>
#include "support/Utils.h"
#include "TestingUtils.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

using namespace MAS;
using namespace OpenMagnetics;

namespace {

struct RealWinding {
    RealWinding() {
        settings.reset();
        clear_databases();
        settings.set_coil_use_real_winding_geometry(true);
    }
    ~RealWinding() { settings.reset(); }
};

OpenMagnetics::Magnetic build(const std::vector<int64_t>& numberTurns, const std::vector<int64_t>& numberParallels) {
    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(OpenMagneticsTesting::get_quick_core("PQ 28/20", OpenMagneticsTesting::get_residual_gap(), 1, "3C97"));
    magnetic.set_coil(OpenMagneticsTesting::get_quick_coil(numberTurns, numberParallels, "PQ 28/20", 1));
    return magnetic;
}

OpenMagnetics::Magnetic at(const OpenMagnetics::Magnetic& magnetic, double fraction) {
    auto section = magnetic;
    section.set_coil(OpenMagnetics::Coil(magnetic.get_coil()).section_at_azimuth(fraction).coil);
    return section;
}

double mean_over_sections(const OpenMagnetics::Magnetic& magnetic, const std::function<double(const OpenMagnetics::Magnetic&)>& quantity) {
    double sum = 0;
    for (double fraction : OpenMagnetics::Coil::azimuthSamples) {
        sum += quantity(at(magnetic, fraction));
    }
    return sum / static_cast<double>(OpenMagnetics::Coil::azimuthSamples.size());
}

}  // namespace

TEST_CASE("The section of a real winding at some way round holds its turns, not its crossings", "[constructive-model][coil][real-winding][abt-3574][smoke-test]") {
    RealWinding guard;
    const std::vector<int64_t> numberTurns = {24, 5};
    const std::vector<int64_t> numberParallels = {1, 2};
    const auto magnetic = build(numberTurns, numberParallels);
    OpenMagnetics::Coil coil = magnetic.get_coil();
    REQUIRE(coil.has_opening_crossings());
    const auto crossings = coil.get_turns_description().value();
    REQUIRE(crossings.size() > 24 + 10);
    for (double fraction : {0.0, 0.3, 1.0}) {
        INFO("fraction " << fraction);
        const auto section = coil.section_at_azimuth(fraction);
        CHECK_FALSE(section.coil.has_opening_crossings());
        const auto turns = section.coil.get_turns_description().value();
        std::map<std::pair<std::string, int64_t>, int64_t> turnsPerConductor;
        double length = 0;
        for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
            ++turnsPerConductor[{turns[turnIndex].get_winding(), turns[turnIndex].get_parallel()}];
            length += turns[turnIndex].get_length();
            CHECK(section.turnPerOriginalTurn.at(section.originalTurn.at(turnIndex)) == turnIndex);
        }
        REQUIRE(turnsPerConductor.size() == 3);
        for (const auto& [conductor, count] : turnsPerConductor) {
            CHECK(count == numberTurns.at(coil.get_winding_index_by_name(conductor.first)));
        }
        CHECK_THAT(length, Catch::Matchers::WithinRel(std::accumulate(crossings.begin(), crossings.end(), 0.0,
                                                      [](double sum, const Turn& turn) { return sum + turn.get_length(); }), 1e-12));
        REQUIRE(section.turnPerOriginalTurn.size() == crossings.size());
        // Each turn runs from its conductor's previous crossing of the layer to its own.
        std::map<std::tuple<std::string, int64_t, std::string>, std::vector<double>> previous;
        for (size_t crossingIndex = 0; crossingIndex < crossings.size(); ++crossingIndex) {
            const auto& crossing = crossings[crossingIndex];
            const auto key = std::make_tuple(crossing.get_winding(), crossing.get_parallel(), crossing.get_layer().value());
            if (crossing.get_length() != 0) {
                const auto position = turns.at(section.turnPerOriginalTurn[crossingIndex]).get_coordinates();
                REQUIRE(previous.contains(key));
                for (size_t axis = 0; axis < 2; ++axis) {
                    CHECK_THAT(position[axis], Catch::Matchers::WithinAbs((1 - fraction) * previous[key][axis] + fraction * crossing.get_coordinates()[axis], 1e-15));
                }
            }
            previous[key] = crossing.get_coordinates();
        }
    }
    CHECK_THROWS_AS(coil.section_at_azimuth(1.5), InvalidInputException);
}

TEST_CASE("Every crossing of a real winding is at the potential of the turns wound before it", "[physical-model][stray-capacitance][real-winding][abt-3574][smoke-test]") {
    RealWinding guard;
    const auto magnetic = build({24, 5}, {1, 2});
    const OpenMagnetics::Coil coil = magnetic.get_coil();
    std::map<std::string, double> voltages;
    for (const auto& winding : coil.get_functional_description()) {
        voltages[winding.get_name()] = 10;
    }
    const auto output = StrayCapacitance::calculate_voltages_per_turn(coil, voltages);
    const auto potentials = output.get_voltage_per_turn().value();
    const auto crossings = coil.get_turns_description().value();
    REQUIRE(potentials.size() == crossings.size());
    std::map<std::pair<std::string, int64_t>, std::pair<double, double>> firstAndLast;
    for (size_t crossingIndex = 0; crossingIndex < crossings.size(); ++crossingIndex) {
        INFO(crossings[crossingIndex].get_name() << " at " << potentials[crossingIndex] << " V");
        CHECK(potentials[crossingIndex] >= 0);
        CHECK(potentials[crossingIndex] <= 10);
        const auto [found, inserted] = firstAndLast.try_emplace({crossings[crossingIndex].get_winding(), crossings[crossingIndex].get_parallel()},
                                                                potentials[crossingIndex], potentials[crossingIndex]);
        found->second.second = potentials[crossingIndex];
    }
    REQUIRE(firstAndLast.size() == 3);
    for (const auto& [conductor, ends] : firstAndLast) {
        CHECK_THAT(ends.first, Catch::Matchers::WithinAbs(10, 1e-9));
        CHECK_THAT(ends.second, Catch::Matchers::WithinAbs(0, 1e-9));
    }
}

TEST_CASE("The leakage of a real winding is that of its turns", "[physical-model][leakage-inductance][real-winding][abt-3574][smoke-test]") {
    auto leakage_of = [](const OpenMagnetics::Magnetic& magnetic) {
        return LeakageInductance().calculate_leakage_inductance(magnetic, 100000).get_leakage_inductance_per_winding()[0].get_nominal().value();
    };
    RealWinding guard;
    const auto magnetic = build({10, 10}, {1, 1});
    REQUIRE(magnetic.get_coil().has_opening_crossings());
    const double leakage = leakage_of(magnetic);
    CHECK_THAT(leakage, Catch::Matchers::WithinRel(mean_over_sections(magnetic, leakage_of), 1e-12));
    // The matrix takes the same energies.
    const auto matrix = LeakageInductance().calculate_leakage_inductance_matrix(magnetic, 100000);
    const double leakageFromMatrix = matrix[0][0] + matrix[1][1] - 2 * matrix[0][1];
    CHECK_THAT(leakageFromMatrix, Catch::Matchers::WithinRel(leakage, 0.02));
}

TEST_CASE("The capacitances of a real winding are those of its turns", "[physical-model][stray-capacitance][real-winding][abt-3574][smoke-test]") {
    RealWinding guard;
    const auto magnetic = build({24, 5}, {1, 2});
    const auto windings = magnetic.get_coil().get_functional_description();
    const auto output = StrayCapacitance().calculate_capacitance(magnetic);
    for (const auto& first : windings) {
        for (const auto& second : windings) {
            const auto of = [&](const OpenMagnetics::Magnetic& section) {
                return StrayCapacitance().calculate_capacitance(section).get_capacitance_among_windings()->at(first.get_name()).at(second.get_name());
            };
            const double capacitance = output.get_capacitance_among_windings()->at(first.get_name()).at(second.get_name());
            INFO(first.get_name() << " to " << second.get_name() << ": " << capacitance * 1e12 << " pF");
            // A winding's own capacitance can still come out 0 (the secondary here): ABT #2741, not this.
            if (first.get_name() != second.get_name()) {
                CHECK(capacitance > 0);
            }
            CHECK_THAT(capacitance, Catch::Matchers::WithinRel(mean_over_sections(magnetic, of), 1e-12));
        }
    }
    // Given per crossing, an opening one holding no energy.
    const auto crossings = magnetic.get_coil().get_turns_description().value();
    CHECK(output.get_voltage_per_turn()->size() == crossings.size());
    const auto energies = output.get_electric_energy_among_turns().value();
    for (const auto& first : crossings) {
        for (const auto& second : crossings) {
            const double energy = energies.at(first.get_name()).at(second.get_name());
            if (first.get_length() == 0 || second.get_length() == 0) {
                CHECK(energy == 0);
            }
        }
    }
}

TEST_CASE("The winding losses of a real winding are those of its turns", "[physical-model][winding-losses][real-winding][abt-3574][smoke-test]") {
    RealWinding guard;
    const double temperature = 25;
    const auto magnetic = build({24, 5}, {1, 2});
    const auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        100000, 100e-6, temperature, WaveformLabel::TRIANGULAR, 2, 0.5, 0, {24.0 / 5.0}).get_operating_point(0);
    auto proximity_of = [&](const WindingLossesOutput& output) {
        double losses = 0;
        const auto lossesPerTurn = output.get_winding_losses_per_turn().value();
        for (const auto& element : lossesPerTurn) {
            const auto proximity = element.get_proximity_effect_losses().value().get_losses_per_harmonic();
            losses += std::accumulate(proximity.begin(), proximity.end(), 0.0);
        }
        return losses;
    };
    const auto output = WindingLosses().calculate_losses(magnetic, operatingPoint, temperature);
    const auto crossings = magnetic.get_coil().get_turns_description().value();
    const auto lossesPerTurn = output.get_winding_losses_per_turn().value();
    REQUIRE(lossesPerTurn.size() == crossings.size());
    for (size_t crossingIndex = 0; crossingIndex < crossings.size(); ++crossingIndex) {
        INFO(crossings[crossingIndex].get_name());
        const double losses = WindingLosses::get_total_winding_losses(lossesPerTurn[crossingIndex]);
        CHECK((crossings[crossingIndex].get_length() == 0) == (losses == 0));
    }
    const double proximity = proximity_of(output);
    CHECK(proximity > 0);
    CHECK_THAT(proximity, Catch::Matchers::WithinRel(mean_over_sections(magnetic, [&](const OpenMagnetics::Magnetic& section) {
        return proximity_of(WindingLosses().calculate_losses(section, operatingPoint, temperature));
    }), 1e-9));
    const auto windings = output.get_winding_losses_per_winding().value();
    double lossesPerWinding = 0;
    for (const auto& element : windings) {
        lossesPerWinding += WindingLosses::get_total_winding_losses(element);
    }
    CHECK_THAT(lossesPerWinding, Catch::Matchers::WithinRel(output.get_winding_losses(), 1e-9));
}

TEST_CASE("A field plot of a real winding draws its turns where its field is", "[support][painter][real-winding][abt-3574][smoke-test]") {
    RealWinding guard;
    settings.set_painter_include_fringing(false);
    const auto magnetic = build({24, 5}, {1, 2});
    const auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(
        100000, 100e-6, 25, WaveformLabel::TRIANGULAR, 2, 0.5, 0, {24.0 / 5.0}).get_operating_point(0);
    const auto output = std::filesystem::path{std::source_location::current().file_name()}.parent_path().append("..").append("output");
    // The wires of a drawing: the circles it holds (a field cell is a rectangle).
    auto wires_of = [&](const std::string& name, const std::function<void(Painter&)>& paint) {
        auto file = output; file.append(name);
        std::filesystem::remove(file);
        Painter painter(file);
        paint(painter);
        const std::string svg = painter.export_svg();
        std::set<std::string> circles;
        const std::regex circle("<circle[^>]*>");
        for (auto match = std::sregex_iterator(svg.begin(), svg.end(), circle); match != std::sregex_iterator(); ++match) {
            circles.insert(std::regex_replace(match->str(), std::regex(R"( class="[^"]*")"), ""));
        }
        return circles;
    };
    const auto section = at(magnetic, OpenMagnetics::Coil::azimuthShown);
    const auto withField = wires_of("abt3574_field_plot.svg", [&](Painter& painter) {
        painter.paint_magnetic_field(operatingPoint, magnetic);
        painter.paint_coil_turns(magnetic);
    });
    const auto sectionAlone = wires_of("abt3574_section_turns.svg", [&](Painter& painter) {
        painter.paint_coil_turns(section);
    });
    const auto crossingsAlone = wires_of("abt3574_crossings.svg", [&](Painter& painter) {
        painter.paint_coil_turns(magnetic);
    });
    REQUIRE_FALSE(sectionAlone.empty());
    CHECK(sectionAlone != crossingsAlone);
    CHECK(withField == sectionAlone);
    // A drawing without a field still shows the real winding's crossings.
    CHECK(crossingsAlone.size() > sectionAlone.size());
}

// ABT #3671: a layer can hold a conductor's station and none of its turns. The design is a candidate of the Magnetic Adviser on
// the flyback inputs of ABT #3536, as the real winder laid it out: Primary 42 x 3, Secondary 5 x 5 in two sections, the second
// holding 2 turns of each parallel in 3 layers. Its third layer holds one station per parallel ("Secondary 0 parallel p turn 5")
// and no turn: the wire climbs onto it and leaves through its lead. Taking the section threw, and the throw ended the adviser
// run with no design.
TEST_CASE("A station alone in its layer belongs to its conductor's neighbouring turn in the section", "[constructive-model][coil][real-winding][abt-3671]") {
    RealWinding guard;
    std::ifstream file(OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "abt3671_station_alone_in_its_layer_flyback_secondary_5x5.json"));
    REQUIRE(file.good());
    const json fixture = json::parse(file);
    OpenMagnetics::Coil coil(fixture["coil"], false);
    const auto crossings = coil.get_turns_description().value();

    std::optional<OpenMagnetics::CoilAtAzimuth> section;
    REQUIRE_NOTHROW(section.emplace(coil.section_at_azimuth(0.5)));

    const auto turns = section->coil.get_turns_description().value();
    const auto revolutions = std::count_if(crossings.begin(), crossings.end(), [](const Turn& crossing) { return crossing.get_length() > 0; });
    CHECK(turns.size() == static_cast<size_t>(revolutions));
    CHECK(revolutions == 42 * 3 + 5 * 5);
    REQUIRE(section->turnPerOriginalTurn.size() == crossings.size());
    size_t alone = 0;
    for (int64_t parallel = 0; parallel < 5; ++parallel) {
        const std::string prefix = "Secondary 0 parallel " + std::to_string(parallel) + " turn ";
        for (size_t crossingIndex = 0; crossingIndex < crossings.size(); ++crossingIndex) {
            if (crossings[crossingIndex].get_name() != prefix + "5") {
                continue;
            }
            ++alone;
            CHECK(crossings[crossingIndex].get_length() == 0);
            const auto& revolution = turns.at(section->turnPerOriginalTurn[crossingIndex]);
            CHECK(revolution.get_name() == prefix + "4_ending");
            CHECK(revolution.get_parallel() == parallel);
        }
    }
    CHECK(alone == 5);
}
