// PLECS exporter output syntax.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <functional>
#include <map>
#include <numbers>
#include <regex>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "processors/CircuitSimulatorInterface.h"
#include "constructive_models/Magnetic.h"
#include "physical_models/MagnetizingInductance.h"
#include "TestingUtils.h"

using namespace OpenMagnetics;

// ABT #2369 (web bug report #195): a Connection's Points were written as one bracket per point,
// "Points [405, 210]; [440, 210]", which PLECS refuses ("syntax error before ;"). PLECS reads them
// as one matrix with a row per point: "Points [405, 210; 440, 210]".
TEST_CASE("PLECS export writes connection Points as one matrix", "[circuit][export][plecs][abt-2369][smoke-test]") {
    auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 39", OpenMagneticsTesting::get_residual_gap(),
                                                             std::vector<int64_t>{10, 5}, 1, "3C97");
    auto coil = magnetic.get_coil();
    coil.wind();
    magnetic.set_coil(coil);

    CircuitSimulatorExporter exporter(CircuitSimulatorExporterModels::PLECS);
    std::string model = exporter.export_magnetic_as_subcircuit(magnetic, 100000.0, 25.0);
    REQUIRE(!model.empty());

    CHECK(model.find("]; [") == std::string::npos);

    const std::regex matrix(R"(^\s*Points\s+\[-?\d+, -?\d+(; -?\d+, -?\d+)+\]\s*$)");
    size_t pointsLines = 0;
    std::istringstream lines(model);
    std::string line;
    while (std::getline(lines, line)) {
        if (line.find("Points") == std::string::npos) {
            continue;
        }
        ++pointsLines;
        INFO(line);
        CHECK(std::regex_match(line, matrix));
    }
    REQUIRE(pointsLines > 0);
}

namespace {

std::string decode_plecs_initialization(const std::string& model) {
    const std::string key = "InitializationCommands base64";
    size_t position = model.find(key);
    REQUIRE(position != std::string::npos);
    std::string encoded;
    std::istringstream lines(model.substr(position + key.size()));
    std::string line;
    while (std::getline(lines, line)) {
        auto first = line.find('"'), last = line.rfind('"');
        if (first == std::string::npos || first == last) break;
        if (line.substr(0, first).find_first_not_of(" ") != std::string::npos) break;
        encoded += line.substr(first + 1, last - first - 1);
    }
    const std::string alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string decoded;
    int bits = 0, value = 0;
    for (char c : encoded) {
        auto index = alphabet.find(c);
        if (index == std::string::npos) break;
        value = (value << 6) + static_cast<int>(index);
        bits += 6;
        if (bits >= 8) {
            bits -= 8;
            decoded.push_back(static_cast<char>((value >> bits) & 0xFF));
        }
    }
    return decoded;
}

// The inductance of the first winding in the exported magnetic circuit: its permeances and connections are read
// from the file and the network is solved between the winding's two magnetic terminals.
double exported_plecs_inductance(const std::string& model) {
    std::map<std::string, double> values;
    std::istringstream init(decode_plecs_initialization(model));
    std::string line;
    const std::regex assignment(R"(^(\w+) = ([-+0-9.eE]+);$)");
    std::smatch match;
    while (std::getline(init, line)) {
        if (std::regex_match(line, match, assignment)) values[match[1]] = std::stod(match[2]);
    }
    auto value_of = [&](const std::string& name) {
        INFO("variable " << name << " is used by the schematic");
        REQUIRE(values.count(name) == 1);
        return values.at(name);
    };

    std::map<std::pair<std::string, int>, std::pair<std::string, int>> parent;
    std::function<std::pair<std::string, int>(std::pair<std::string, int>)> root = [&](std::pair<std::string, int> pin) {
        if (!parent.count(pin)) parent[pin] = pin;
        return parent[pin] == pin ? pin : parent[pin] = root(parent[pin]);
    };
    const std::regex connection("Type          Magnetic\\n\\s*SrcComponent  \"(\\w+)\"\\n\\s*SrcTerminal   (\\d+)\\n(?:\\s*Points[^\\n]*\\n)?\\s*DstComponent  \"(\\w+)\"\\n\\s*DstTerminal   (\\d+)");
    for (std::sregex_iterator it(model.begin(), model.end(), connection), end; it != end; ++it) {
        parent[root({(*it)[1], std::stoi((*it)[2])})] = root({(*it)[3], std::stoi((*it)[4])});
    }
    const std::regex component("Components/(P_sat|P_air)\"\\n\\s*Name          \"(\\w+)\"([\\s\\S]*?)\\n    \\}");
    const double mu0 = 4e-7 * std::numbers::pi;
    std::vector<std::tuple<std::pair<std::string, int>, std::pair<std::string, int>, double>> branches;
    for (std::sregex_iterator it(model.begin(), model.end(), component), end; it != end; ++it) {
        const std::string body = (*it)[3];
        auto parameter = [&](const std::string& name) {
            std::smatch found;
            REQUIRE(std::regex_search(body, found, std::regex("\"" + name + "\"\\s*Value\\s*\"(\\w+)\"")));
            return value_of(found[1]);
        };
        const double permeability = (*it)[1] == "P_sat" ? mu0 * value_of("mu_r") : mu0;
        branches.push_back({root({(*it)[2], 1}), root({(*it)[2], 2}), permeability * parameter("A") / parameter("l")});
    }
    const auto in = root({"MagInt_w0", 3}), out = root({"MagInt_w0", 4});
    std::map<std::pair<std::string, int>, size_t> nodes;
    for (auto& [a, b, permeance] : branches) {
        for (const auto& pin : {a, b}) if (pin != out && !nodes.count(pin)) nodes.emplace(pin, nodes.size());
    }
    REQUIRE(nodes.count(in) == 1);
    const size_t n = nodes.size();
    std::vector<std::vector<double>> matrix(n, std::vector<double>(n + 1, 0));
    for (auto& [a, b, permeance] : branches) {
        if (a != out) matrix[nodes[a]][nodes[a]] += permeance;
        if (b != out) matrix[nodes[b]][nodes[b]] += permeance;
        if (a != out && b != out) { matrix[nodes[a]][nodes[b]] -= permeance; matrix[nodes[b]][nodes[a]] -= permeance; }
    }
    matrix[nodes[in]][n] = 1;
    for (size_t column = 0; column < n; ++column) {
        size_t pivot = column;
        for (size_t row = column; row < n; ++row) if (std::fabs(matrix[row][column]) > std::fabs(matrix[pivot][column])) pivot = row;
        std::swap(matrix[pivot], matrix[column]);
        INFO("every permeance of the exported circuit is connected");
        REQUIRE(std::fabs(matrix[column][column]) > 1e-15);
        for (size_t row = 0; row < n; ++row) {
            if (row == column) continue;
            const double factor = matrix[row][column] / matrix[column][column];
            for (size_t k = column; k <= n; ++k) matrix[row][k] -= factor * matrix[column][k];
        }
    }
    const double reluctance = matrix[nodes[in]][n] / matrix[nodes[in]][nodes[in]];
    const double turns = value_of("n_turns");
    return turns * turns / reluctance;
}

}  // namespace

// ABT #3891, #3892, #3893: the exported core must be the core. An ungapped ring carried an air path as long as itself
// (0.163 uH for 479 uH), a U core used a left leg it does not have, and the gaps of the outer legs were left out.
// Compared without fringing: the circuit's air gaps are l / (mu0 A).
TEST_CASE("PLECS export carries the magnetic circuit of the core", "[circuit][export][plecs][abt-3891][abt-3892][smoke-test]") {
    struct Case { std::string shape; json gapping; };
    const std::vector<Case> cases = {
        {"T 40/24/16", json::array()},
        {"U 93/76/30", OpenMagneticsTesting::get_ground_gap(5e-4)},
        {"U 93/76/30", OpenMagneticsTesting::get_spacer_gap(5e-4)},
        {"ETD 49", OpenMagneticsTesting::get_ground_gap(5e-4)},
        {"ETD 49", OpenMagneticsTesting::get_spacer_gap(5e-4)},
        {"ETD 49", OpenMagneticsTesting::get_distributed_gap(2e-4, 3)},
    };
    for (const auto& testCase : cases) {
        const bool toroid = testCase.shape[0] == 'T';
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(OpenMagneticsTesting::get_quick_core(testCase.shape, testCase.gapping, 1, "3C95"));
        magnetic.set_coil(OpenMagneticsTesting::get_quick_coil({10}, {1}, testCase.shape, 1,
            toroid ? MAS::WindingOrientation::CONTIGUOUS : MAS::WindingOrientation::OVERLAPPING, MAS::WindingOrientation::OVERLAPPING,
            MAS::CoilAlignment::CENTERED, MAS::CoilAlignment::CENTERED, {OpenMagnetics::find_wire_by_name("Round 1.00 - Grade 1")}));
        MAS::MagneticManufacturerInfo manufacturerInfo;
        manufacturerInfo.set_name("test");
        manufacturerInfo.set_reference("part");
        magnetic.set_manufacturer_info(manufacturerInfo);

        const double expected = OpenMagnetics::resolve_dimensional_values(MagnetizingInductance(ReluctanceModels::CLASSIC)
            .calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
        CircuitSimulatorExporter exporter(CircuitSimulatorExporterModels::PLECS);
        const double exported = exported_plecs_inductance(exporter.export_magnetic_as_subcircuit(magnetic, 100000.0, 25.0));
        CAPTURE(testCase.shape, testCase.gapping.dump(), expected, exported);
        CHECK(std::fabs(exported - expected) < 0.05 * expected);
    }
}
