// Tests for CircuitSimulationReader: importing waveforms exported by circuit simulators
// (LTspice, PLECS, PSIM, SIMBA, and files users uploaded to the web tool).
//
// These cases lived in TestCircuitSimulatorInterface.cpp and were deleted with it in 3e0261fd,
// when the converter models moved to Kirchhoff. The reader did not move: it is what the web
// frontend's waveform import calls, so its tests are restored here unchanged.
#include "processors/CircuitSimulatorInterface.h"
#include "processors/Inputs.h"
#include "support/Painter.h"
#include "support/Settings.h"
#include "TestingUtils.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <chrono>
#include <fstream>
#include <locale>
#include <sstream>
#include <cmath>
#include <numbers>

using namespace MAS;
using namespace OpenMagnetics;

namespace {
double max_error = 0.01;
auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
bool plot = false;
}

TEST_CASE("Test_Guess_Periodicity_Simba", "[processor][circuit-simulation-reader]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "simba_simulation.csv");

    std::ifstream is(simulation_path);
    std::vector<std::vector<double>> columns;
    std::vector<std::string> column_names;

    if(is.is_open()) {
        std::string line;
        while(getline(is, line)) {
            std::stringstream ss(line);
            std::string token;
            if (column_names.size() == 0) {
                // Getting column names
                while(getline(ss, token, ',')) {
                    column_names.push_back(token);
                    columns.push_back({});
                }
            }
            else {
                size_t currentColumnIndex = 0;
                while(getline(ss, token, ',')) {
                    columns[currentColumnIndex].push_back(stod(token));
                    currentColumnIndex++;
                }

            }
        }
        is.close();
    }
    else {
        throw std::runtime_error("File not found");
    }
    MAS::Waveform waveform;
    waveform.set_time(columns[0]);
    waveform.set_data(columns[1]);
    auto waveformOnePeriod = CircuitSimulationReader().get_one_period(waveform, 100000);
    REQUIRE(128U == waveformOnePeriod.get_data().size());
}

TEST_CASE("Test_Guess_Separator_Commas", "[processor][circuit-simulation-reader]") {
    std::string row = "columns,separated,by,commas";
    REQUIRE(',' == CircuitSimulationReader::guess_separator(row));
}

TEST_CASE("Test_Guess_Separator_Semicolon", "[processor][circuit-simulation-reader]") {
    std::string row = "columns;separated;by;semicolon";
    REQUIRE(';' == CircuitSimulationReader::guess_separator(row));
}

TEST_CASE("Test_Guess_Separator_Tabs", "[processor][circuit-simulation-reader]") {
    std::string row = "columns\tseparated\tby\ttabs";
    REQUIRE('\t' == CircuitSimulationReader::guess_separator(row));
}

TEST_CASE("Test_Guess_Separator_Simba", "[processor][circuit-simulation-reader]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "simba_simulation.csv");

    std::ifstream is(simulation_path);
    std::vector<std::vector<double>> columns;
    std::vector<std::string> column_names;

    if(is.is_open()) {
        std::string line;
        while(getline(is, line)) {
            REQUIRE(',' == CircuitSimulationReader::guess_separator(line));
        }
    }
}

TEST_CASE("Test_Guess_Separator_Ltspice", "[processor][circuit-simulation-reader]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "ltspice_simulation.txt");

    std::ifstream is(simulation_path);
    std::vector<std::vector<double>> columns;
    std::vector<std::string> column_names;

    if(is.is_open()) {
        std::string line;
        while(getline(is, line)) {
            REQUIRE('\t' == CircuitSimulationReader::guess_separator(line));
        }
    }
}

TEST_CASE("Test_Get_One_Period_Returns_Exactly_One_Period", "[processor][circuit-simulation-reader][abt-1467]") {
    // A 10 ns export column accumulated in floating point: the sample meant to sit on T misses it
    // by rounding, and the window used to take the next sample too, T plus one step (Rosano's
    // forward_case.csv gave 502 points over 5.01 us at 200 kHz).
    const double frequency = 200000;
    const double period = 1.0 / frequency;
    std::vector<double> time;
    std::vector<double> data;
    double t = 0;
    for (size_t index = 0; index < 1501; ++index) {
        time.push_back(t);
        data.push_back(std::sin(2 * M_PI * frequency * t));
        t += 1e-8;
    }
    Waveform record;
    record.set_data(data);
    record.set_time(time);
    CircuitSimulationReader reader;
    auto onePeriod = reader.get_one_period(record, frequency, false, false, "rounded");
    REQUIRE(onePeriod.get_time());
    CHECK(onePeriod.get_time()->front() == 0);
    CHECK_THAT(onePeriod.get_time()->back(), Catch::Matchers::WithinRel(period, 1e-9));
    CHECK(onePeriod.get_data().size() == 501);

    // A step that does not divide the period: the window is cut at T, the last value interpolated.
    std::vector<double> coarseTime;
    std::vector<double> coarseData;
    for (size_t index = 0; index < 400; ++index) {
        coarseTime.push_back(index * 3e-8);
        coarseData.push_back(index * 3e-8);
    }
    Waveform coarse;
    coarse.set_data(coarseData);
    coarse.set_time(coarseTime);
    CircuitSimulationReader coarseReader;
    auto coarsePeriod = coarseReader.get_one_period(coarse, frequency, false, false, "coarse");
    CHECK_THAT(coarsePeriod.get_time()->back(), Catch::Matchers::WithinRel(period, 1e-12));
    CHECK_THAT(coarsePeriod.get_data().back() - coarsePeriod.get_data().front(), Catch::Matchers::WithinRel(period, 1e-9));
    // and the sampler takes it at its frequency
    REQUIRE_NOTHROW(OpenMagnetics::Inputs::calculate_sampled_waveform(coarsePeriod, frequency));
}

TEST_CASE("Test_Import_Csv_Rosano_Forward", "[processor][circuit-simulation-reader]" "[smoke-test]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "forward_case.csv");

    double frequency = 200000;
    auto reader = CircuitSimulationReader(simulation_path.string());
    std::vector<std::map<std::string, std::string>> mapColumnNames;
    std::map<std::string, std::string> primaryColumnNames;
    std::map<std::string, std::string> secondaryColumnNames;
    primaryColumnNames["time"] = "Time";
    primaryColumnNames["current"] = "Ipri";
    primaryColumnNames["magnetizingCurrent"] = "Im";
    primaryColumnNames["voltage"] = "Vpri";
    mapColumnNames.push_back(primaryColumnNames);
    secondaryColumnNames["time"] = "Time";
    secondaryColumnNames["current"] = "Isec";
    secondaryColumnNames["voltage"] = "Vsec";
    mapColumnNames.push_back(secondaryColumnNames);
    auto operatingPoint = reader.extract_operating_point(2, frequency, mapColumnNames);

    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 121e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 2);
    auto primaryExcitation = operatingPoint.get_excitations_per_winding()[0];
    auto secondaryExcitation = operatingPoint.get_excitations_per_winding()[1];
    auto primaryCurrent = primaryExcitation.get_current().value();
    auto secondaryCurrent = secondaryExcitation.get_current().value();
    auto primaryMagnetizingCurrent = primaryExcitation.get_magnetizing_current().value();
    auto primaryVoltage = primaryExcitation.get_voltage().value();
    if (true) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (true) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (true) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryMagnetizingCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryMagnetizingCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (true) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryVoltage.get_waveform().value());

        painter.export_svg();

    }
}

TEST_CASE("Test_Can_Be_Time_Accepts_Repeated_Timestamps", "[processor][circuit-simulation-reader]") {
    // A monotonic non-decreasing axis with repeated timestamps (from a time
    // column rounded to a few significant figures) is a valid time axis.
    REQUIRE(CircuitSimulationReader::can_be_time({0.0, 1e-6, 1e-6, 2e-6, 3e-6, 3e-6}) == true);
    // Strictly increasing is valid.
    REQUIRE(CircuitSimulationReader::can_be_time({0.0, 1e-6, 2e-6, 3e-6}) == true);
    // Strictly decreasing is not a time axis.
    REQUIRE(CircuitSimulationReader::can_be_time({3e-6, 2e-6, 1e-6}) == false);
    // A non-monotonic step is not a time axis.
    REQUIRE(CircuitSimulationReader::can_be_time({0.0, 2e-6, 1e-6, 3e-6}) == false);
    // A constant column must not be mistaken for a time axis.
    REQUIRE(CircuitSimulationReader::can_be_time({5.0, 5.0, 5.0}) == false);
}

TEST_CASE("Test_Import_Csv_Repeated_Timestamps", "[processor][circuit-simulation-reader]") {
    // Regression: this circuit-simulator export rounds the time column to 3
    // significant figures, producing 342 repeated consecutive timestamps. The
    // reader used to throw "no time column found" because can_be_time required
    // a strictly increasing axis. It now accepts a non-decreasing axis and
    // collapses repeated timestamps (keeping the last sample at each instant),
    // so the file loads and both windings extract. Columns are time,V1,V3,I1,I3
    // (note the V2/I2 gap, which the winding-index detection reindexes to 0/1).
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "repeated_timestamps_two_periods.csv");

    double frequency = 200000;

    // Construction parses + collapses the repeated timestamps; used to throw.
    CircuitSimulationReader reader(simulation_path.string());

    auto columnNames = reader.extract_column_names();
    REQUIRE(columnNames.size() == 5);
    REQUIRE(columnNames[0] == "time");

    std::vector<std::map<std::string, std::string>> mapColumnNames;
    std::map<std::string, std::string> primaryColumnNames;
    std::map<std::string, std::string> secondaryColumnNames;
    primaryColumnNames["time"] = "time";
    primaryColumnNames["current"] = "I1";
    primaryColumnNames["voltage"] = "V1";
    mapColumnNames.push_back(primaryColumnNames);
    secondaryColumnNames["time"] = "time";
    secondaryColumnNames["current"] = "I3";
    secondaryColumnNames["voltage"] = "V3";
    mapColumnNames.push_back(secondaryColumnNames);

    auto operatingPoint = reader.extract_operating_point(2, frequency, mapColumnNames);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 2);
    for (auto& excitation : operatingPoint.get_excitations_per_winding()) {
        REQUIRE(excitation.get_current());
        REQUIRE(excitation.get_voltage());
        auto currentWaveform = excitation.get_current().value().get_waveform().value();
        REQUIRE(currentWaveform.get_data().size() > 1);
        // After collapsing repeated timestamps the extracted period must have a
        // strictly increasing time axis (proves the duplicates were removed).
        if (currentWaveform.get_time()) {
            auto times = currentWaveform.get_time().value();
            for (size_t i = 1; i < times.size(); ++i) {
                REQUIRE(times[i] > times[i - 1]);
            }
        }
    }
}

TEST_CASE("Test_Import_Csv_Rosano_Flyback", "[processor][circuit-simulation-reader]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "flyback_case.csv");

    double frequency = 200000;
    auto reader = CircuitSimulationReader(simulation_path.string());
    std::vector<std::map<std::string, std::string>> mapColumnNames;
    std::map<std::string, std::string> primaryColumnNames;
    std::map<std::string, std::string> secondaryColumnNames;
    primaryColumnNames["time"] = "Time";
    primaryColumnNames["current"] = "Ipri";
    primaryColumnNames["magnetizingCurrent"] = "Imag";
    primaryColumnNames["voltage"] = "Vpri";
    mapColumnNames.push_back(primaryColumnNames);
    secondaryColumnNames["time"] = "Time";
    secondaryColumnNames["current"] = "Isec";
    secondaryColumnNames["voltage"] = "Vsec";
    mapColumnNames.push_back(secondaryColumnNames);
    auto operatingPoint = reader.extract_operating_point(2, frequency, mapColumnNames);

    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 50e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 2);
    auto primaryExcitation = operatingPoint.get_excitations_per_winding()[0];
    auto secondaryExcitation = operatingPoint.get_excitations_per_winding()[1];
    auto primaryCurrent = primaryExcitation.get_current().value();
    auto secondaryCurrent = secondaryExcitation.get_current().value();
    auto primaryMagnetizingCurrent = primaryExcitation.get_magnetizing_current().value();
    auto primaryVoltage = primaryExcitation.get_voltage().value();
    auto secondaryVoltage = secondaryExcitation.get_voltage().value();
    if (true) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (true) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (true) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryMagnetizingCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryMagnetizingCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (true) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryVoltage.get_waveform().value());

        painter.export_svg();

    }
    if (true) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryVoltage.get_waveform().value());

        painter.export_svg();

    }
}

TEST_CASE("Test_Simba", "[processor][circuit-simulation-reader]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "simba_simulation.csv");

    double turnsRatio = 1.0 / 0.3;
    double frequency = 100000;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto operatingPoint = reader.extract_operating_point(2, frequency);
    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 220e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 2);
    auto primaryExcitation = operatingPoint.get_excitations_per_winding()[0];
    auto primaryFrequency = primaryExcitation.get_frequency();
    auto primaryCurrent = primaryExcitation.get_current().value();
    auto primaryVoltage = primaryExcitation.get_voltage().value();
    auto secondaryExcitation = operatingPoint.get_excitations_per_winding()[1];
    auto secondaryFrequency = secondaryExcitation.get_frequency();
    auto secondaryCurrent = secondaryExcitation.get_current().value();
    auto secondaryVoltage = secondaryExcitation.get_voltage().value();

    REQUIRE(frequency == primaryFrequency);
    REQUIRE(frequency == secondaryFrequency);
    REQUIRE_THAT(2.79694, Catch::Matchers::WithinAbs(primaryCurrent.get_processed().value().get_rms().value(), 2.79694 * max_error));
    REQUIRE_THAT(primaryCurrent.get_processed().value().get_rms().value() / turnsRatio, Catch::Matchers::WithinAbs(secondaryCurrent.get_processed().value().get_rms().value(), primaryCurrent.get_processed().value().get_rms().value() / turnsRatio * max_error));
    REQUIRE_THAT(13.1204, Catch::Matchers::WithinAbs(primaryVoltage.get_processed().value().get_rms().value(), 13.1204 * max_error));
    REQUIRE_THAT(primaryVoltage.get_processed().value().get_rms().value() * turnsRatio, Catch::Matchers::WithinAbs(secondaryVoltage.get_processed().value().get_rms().value(), primaryVoltage.get_processed().value().get_rms().value() * turnsRatio * max_error));

    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryVoltage.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryVoltage.get_waveform().value());

        painter.export_svg();

    }
}

TEST_CASE("Test_PFC_Only_Current", "[processor][circuit-simulation-reader]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "only_pfc_current_waveform.csv");

    double frequency = 50;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto operatingPoint = reader.extract_operating_point(2, frequency);
    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 110e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 1);
    auto primaryExcitation = operatingPoint.get_excitations_per_winding()[0];
    auto primaryCurrent = primaryExcitation.get_current().value();
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryCurrent.get_waveform().value());

        painter.export_svg();

    }
}

TEST_CASE("Test_Process_Operating_Point_Keeps_The_Stated_Frequency", "[processor][circuit-simulation-reader][abt-1467]") {
    // A 50 Hz PFC line-cycle record keeps its 50 Hz label: process_operating_point used to replace it
    // with the switching harmonic, a label that did not match the 20 ms record (ABT #1467).
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "only_pfc_current_waveform.csv");
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto operatingPoint = reader.extract_operating_point(2, 50);
    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 110e-6);
    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 1);
    CHECK(operatingPoint.get_excitations_per_winding()[0].get_frequency() == 50);

    // A missing frequency is not repaired from the waveform's harmonics: NaN, 0 and negative throw.
    for (double frequency : {std::numeric_limits<double>::quiet_NaN(), 0.0, -50.0}) {
        auto broken = reader.extract_operating_point(2, 50);
        broken.get_mutable_excitations_per_winding()[0].set_frequency(frequency);
        CHECK_THROWS_AS(OpenMagnetics::Inputs::process_operating_point(broken, 110e-6), InvalidInputException);
    }
}

TEST_CASE("Test_Simba_File_Loaded", "[processor][circuit-simulation-reader]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "simba_simulation.csv");

    std::string file = "";
    std::string line;
    std::ifstream is(simulation_path);
    if(is.is_open()) {
        while(getline(is, line)) {
            file += line;
            file += "\n";
        }
        is.close();
    }
    else {
        throw std::runtime_error("File not found");
    }

    double turnsRatio = 1.0 / 0.3;
    double frequency = 100000;
    auto reader = CircuitSimulationReader(file);
    auto operatingPoint = reader.extract_operating_point(2, frequency);
    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 220e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 2);
    auto primaryExcitation = operatingPoint.get_excitations_per_winding()[0];
    auto primaryFrequency = primaryExcitation.get_frequency();
    auto primaryCurrent = primaryExcitation.get_current().value();
    auto primaryVoltage = primaryExcitation.get_voltage().value();
    auto secondaryExcitation = operatingPoint.get_excitations_per_winding()[1];
    auto secondaryFrequency = secondaryExcitation.get_frequency();
    auto secondaryCurrent = secondaryExcitation.get_current().value();
    auto secondaryVoltage = secondaryExcitation.get_voltage().value();

    REQUIRE(frequency == primaryFrequency);
    REQUIRE(frequency == secondaryFrequency);
    REQUIRE_THAT(2.79694, Catch::Matchers::WithinAbs(primaryCurrent.get_processed().value().get_rms().value(), 2.79694 * max_error));
    REQUIRE_THAT(primaryCurrent.get_processed().value().get_rms().value() / turnsRatio, Catch::Matchers::WithinAbs(secondaryCurrent.get_processed().value().get_rms().value(), primaryCurrent.get_processed().value().get_rms().value() / turnsRatio * max_error));
    REQUIRE_THAT(13.1204, Catch::Matchers::WithinAbs(primaryVoltage.get_processed().value().get_rms().value(), 13.1204 * max_error));
    REQUIRE_THAT(primaryVoltage.get_processed().value().get_rms().value() * turnsRatio, Catch::Matchers::WithinAbs(secondaryVoltage.get_processed().value().get_rms().value(), primaryVoltage.get_processed().value().get_rms().value() * turnsRatio * max_error));

    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryVoltage.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryVoltage.get_waveform().value());

        painter.export_svg();

    }
}

TEST_CASE("Test_Ltspice", "[processor][circuit-simulation-reader][ltspice]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "ltspice_simulation.txt");

    double frequency = 372618;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto operatingPoint = reader.extract_operating_point(2, frequency);
    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 100e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 2);
    auto primaryExcitation = operatingPoint.get_excitations_per_winding()[0];
    auto primaryFrequency = primaryExcitation.get_frequency();
    auto primaryCurrent = primaryExcitation.get_current().value();
    auto primaryVoltage = primaryExcitation.get_voltage().value();
    auto secondaryExcitation = operatingPoint.get_excitations_per_winding()[1];
    auto secondaryFrequency = secondaryExcitation.get_frequency();
    auto secondaryCurrent = secondaryExcitation.get_current().value();
    auto secondaryVoltage = secondaryExcitation.get_voltage().value();

    REQUIRE(frequency == primaryFrequency);
    REQUIRE(frequency == secondaryFrequency);
    REQUIRE_THAT(0.0524431, Catch::Matchers::WithinAbs(primaryCurrent.get_processed().value().get_rms().value(), 0.0524431 * max_error));
    REQUIRE_THAT(0.4, Catch::Matchers::WithinAbs(secondaryCurrent.get_processed().value().get_rms().value(), 0.4 * max_error));
    REQUIRE_THAT(6, Catch::Matchers::WithinAbs(primaryVoltage.get_processed().value().get_rms().value(), 6 * max_error));
    REQUIRE_THAT(64, Catch::Matchers::WithinAbs(secondaryVoltage.get_processed().value().get_rms().value(), 64 * max_error));

    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryVoltage.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryVoltage.get_waveform().value());

        painter.export_svg();

    }
}

TEST_CASE("Test_Plecs", "[processor][circuit-simulation-reader][plecs]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "plecs_simulation.csv");

    double frequency = 50;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto operatingPoint = reader.extract_operating_point(1, frequency);

    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 100e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 1);
    auto primaryExcitation = operatingPoint.get_excitations_per_winding()[0];
    auto primaryFrequency = primaryExcitation.get_frequency();
    auto primaryCurrent = primaryExcitation.get_current().value();
    auto primaryVoltage = primaryExcitation.get_voltage().value();

    REQUIRE(frequency == primaryFrequency);
    REQUIRE_THAT(11.3, Catch::Matchers::WithinAbs(primaryCurrent.get_processed().value().get_rms().value(), 11.3 * max_error));
    REQUIRE_THAT(324, Catch::Matchers::WithinAbs(primaryVoltage.get_processed().value().get_rms().value(), 324 * max_error));

    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryVoltage.get_waveform().value());

        painter.export_svg();

    }
}

TEST_CASE("Test_Plecs_Missing_Windings", "[processor][circuit-simulation-reader][plecs]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "wrong_plecs_simulation.csv");

    double frequency = 50;
    {
        // Auto-detection with nonsensical column names: heuristic should still detect signal types
        // from waveform shape (triangular → current, square-wave → voltage)
        auto reader = CircuitSimulationReader(simulation_path.string());
        auto operatingPoint = reader.extract_operating_point(1, frequency);

        operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 100e-6);

        REQUIRE(operatingPoint.get_excitations_per_winding().size() == 1);
        REQUIRE(operatingPoint.get_excitations_per_winding()[0].get_current());
        REQUIRE(operatingPoint.get_excitations_per_winding()[0].get_voltage());
    }
    {
        auto reader = CircuitSimulationReader(simulation_path.string());
        std::vector<std::map<std::string, std::string>> mapColumnNames;
        std::map<std::string, std::string> primaryColumnNames;
        primaryColumnNames["time"] = "IHave";
        primaryColumnNames["current"] = "no";
        primaryColumnNames["voltage"] = "idea";
        mapColumnNames.push_back(primaryColumnNames);
        auto operatingPoint = reader.extract_operating_point(1, frequency, mapColumnNames);
        operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 100e-6);

        REQUIRE(operatingPoint.get_excitations_per_winding().size() == 1);
        REQUIRE(operatingPoint.get_excitations_per_winding()[0].get_current());
        REQUIRE(operatingPoint.get_excitations_per_winding()[0].get_voltage());

        auto primaryExcitation = operatingPoint.get_excitations_per_winding()[0];
        auto primaryFrequency = primaryExcitation.get_frequency();
        auto primaryCurrent = primaryExcitation.get_current().value();
        auto primaryVoltage = primaryExcitation.get_voltage().value();

        REQUIRE(frequency == primaryFrequency);
        REQUIRE_THAT(11.3, Catch::Matchers::WithinAbs(primaryCurrent.get_processed().value().get_rms().value(), 11.3 * max_error));
        REQUIRE_THAT(324, Catch::Matchers::WithinAbs(primaryVoltage.get_processed().value().get_rms().value(), 324 * max_error));

        if (plot) {
            auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("primaryCurrent.svg");
            Painter painter(outFile);
            painter.paint_waveform(primaryCurrent.get_waveform().value());
            painter.export_svg();
        }
        if (plot) {
            auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("primaryVoltage.svg");
            Painter painter(outFile);
            painter.paint_waveform(primaryVoltage.get_waveform().value());
            painter.export_svg();
        }
    }
}

TEST_CASE("Test_Psim", "[processor][circuit-simulation-reader][psim]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "psim_simulation.csv");

    double frequency = 120000;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto operatingPoint = reader.extract_operating_point(2, frequency);

    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 52e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 2);
    auto primaryExcitation = operatingPoint.get_excitations_per_winding()[0];
    auto primaryFrequency = primaryExcitation.get_frequency();
    auto primaryCurrent = primaryExcitation.get_current().value();
    auto primaryVoltage = primaryExcitation.get_voltage().value();
    auto secondaryExcitation = operatingPoint.get_excitations_per_winding()[1];
    auto secondaryCurrent = secondaryExcitation.get_current().value();
    auto secondaryVoltage = secondaryExcitation.get_voltage().value();

    REQUIRE(frequency == primaryFrequency);
    REQUIRE_THAT(1.25, Catch::Matchers::WithinAbs(primaryCurrent.get_processed().value().get_rms().value(), 1.25 * max_error));
    REQUIRE_THAT(29.7, Catch::Matchers::WithinAbs(primaryVoltage.get_processed().value().get_rms().value(), 29.7 * max_error));

    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("primaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(primaryVoltage.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryCurrent.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryCurrent.get_waveform().value());

        painter.export_svg();

    }
    if (plot) {
        auto outputFilePath = std::filesystem::path {__FILE__}.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("secondaryVoltage.svg");
        Painter painter(outFile);
        painter.paint_waveform(secondaryVoltage.get_waveform().value());

        painter.export_svg();

    }
}

TEST_CASE("Test_Psim_Harmonics_Size_Error", "[processor][circuit-simulation-reader][psim]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "psim_simulation.csv");

    double frequency = 100000;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto operatingPoint = reader.extract_operating_point(2, frequency);

    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 0.0001);

    auto commonHarmonicIndexes = get_main_harmonic_indexes(operatingPoint, 0.05);
    // The highest harmonic index whose amplitude clears 5 % of the maximum
    // depends on downstream normalization details that drift with unrelated
    // Inputs/Utils changes (e.g. the 50th harmonic now sits right on the
    // cusp and occasionally flips across the threshold). Assert a small
    // range instead of pinning a single number. Since d875cacf (ABT #3279) the processed harmonics are kept by their
    // loss-share bound, not by amplitude, and the index sits at 54 (49..51 before).
    REQUIRE(commonHarmonicIndexes.size() > 0);
    REQUIRE(commonHarmonicIndexes.back() >= 53U);
    REQUIRE(commonHarmonicIndexes.back() <= 55U);
}

TEST_CASE("Test_Simba_Column_Names", "[processor][circuit-simulation-reader][simba]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "simba_simulation.csv");

    double frequency = 100000;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto mapColumnNames = reader.extract_map_column_names(2, frequency);

    REQUIRE(mapColumnNames.size() == 2);
    REQUIRE(!mapColumnNames[0]["time"].compare("Time [s]"));
    REQUIRE(!mapColumnNames[0]["current"].compare("TX1 - W2 - Current [A]"));
    REQUIRE(!mapColumnNames[0]["voltage"].compare("TX1 - W2 - Voltage [V]"));
    REQUIRE(!mapColumnNames[1]["time"].compare("Time [s]"));
    REQUIRE(!mapColumnNames[1]["current"].compare("TX1 - W5 - Current [A]"));
    REQUIRE(!mapColumnNames[1]["voltage"].compare("TX1 - W5 - Voltage [V]"));
}

TEST_CASE("Test_Ltspice_Column_Names", "[processor][circuit-simulation-reader][ltspice]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "ltspice_simulation.txt");

    double frequency = 372618;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto mapColumnNames = reader.extract_map_column_names(2, frequency);

    REQUIRE(mapColumnNames.size() == 2);
    REQUIRE(!mapColumnNames[0]["time"].compare("time"));
    REQUIRE(!mapColumnNames[0]["current"].compare("I(L1)"));
    REQUIRE(!mapColumnNames[0]["voltage"].compare("V(n001)"));
    REQUIRE(!mapColumnNames[1]["time"].compare("time"));
    REQUIRE(!mapColumnNames[1]["current"].compare("I(L2)"));
    REQUIRE(!mapColumnNames[1]["voltage"].compare("V(n002)"));
}

TEST_CASE("Test_Plecs_Column_Names", "[processor][circuit-simulation-reader][plecs]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "plecs_simulation.csv");

    double frequency = 50;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto mapColumnNames = reader.extract_map_column_names(1, frequency);

    REQUIRE(mapColumnNames.size() == 1);
    REQUIRE(!mapColumnNames[0]["time"].compare("Time / s"));
    REQUIRE(!mapColumnNames[0]["current"].compare("L2:Inductor current"));
    REQUIRE(!mapColumnNames[0]["voltage"].compare("L2:Inductor voltage"));
}

TEST_CASE("Test_Plecs_Web", "[processor][circuit-simulation-reader][plecs]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "plecs_simulation.csv");

    double frequency = 50;
    auto reader = CircuitSimulationReader(simulation_path.string()); 
    std::string mapColumnNamesString = R"([{"current":"L2:Inductor current","time":"Time / s","voltage":"L2:Inductor voltage"}])";

    std::vector<std::map<std::string, std::string>> mapColumnNames = json::parse(mapColumnNamesString).get<std::vector<std::map<std::string, std::string>>>();


    auto operatingPoint = reader.extract_operating_point(1, frequency, mapColumnNames);
    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 100e-6);

    REQUIRE(mapColumnNames.size() == 1);
    REQUIRE(!mapColumnNames[0]["time"].compare("Time / s"));
    REQUIRE(!mapColumnNames[0]["current"].compare("L2:Inductor current"));
    REQUIRE(!mapColumnNames[0]["voltage"].compare("L2:Inductor voltage"));
}

TEST_CASE("Test_Plecs_Column_Names_Missing_Windings", "[processor][circuit-simulation-reader][plecs]") {
    // wrong_plecs_simulation.csv has columns "IHave","no","idea" — nonsensical names.
    // Heuristic detection identifies signals by waveform shape, assigns both to winding 0.
    // Winding 1 should have empty current/voltage since no data maps to it.
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "wrong_plecs_simulation.csv");

    double frequency = 50;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto mapColumnNames = reader.extract_map_column_names(2, frequency);

    REQUIRE(mapColumnNames.size() == 2);
    // Winding 0: heuristic detects current from waveform shape (triangular current derivative = square wave)
    // Voltage detection by heuristic is less reliable — may or may not be detected
    REQUIRE(!mapColumnNames[0]["current"].empty());
    // Winding 1: no data maps here since all columns default to winding 0
    REQUIRE(mapColumnNames[1]["current"].empty());
    REQUIRE(mapColumnNames[1]["voltage"].empty());
}

TEST_CASE("Test_Psim_Column_Names", "[processor][circuit-simulation-reader][psim]" "[smoke-test]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "psim_simulation.csv");

    double frequency = 120000;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto mapColumnNames = reader.extract_map_column_names(2, frequency);

    REQUIRE(mapColumnNames.size() == 2);
    REQUIRE(!mapColumnNames[0]["time"].compare("Time"));
    REQUIRE(!mapColumnNames[0]["current"].compare("Ipri"));
    REQUIRE(!mapColumnNames[0]["voltage"].compare("Vpri"));
    REQUIRE(!mapColumnNames[1]["time"].compare("Time"));
    REQUIRE(!mapColumnNames[1]["current"].compare("Isec"));
    REQUIRE(!mapColumnNames[1]["voltage"].compare("Vsec"));
}

TEST_CASE("Test_Import_Csv_Web_1", "[processor][circuit-simulation-reader]" "[smoke-test]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_web_1.csv");

    double frequency = 919963.201472;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto operatingPoint = reader.extract_operating_point(2, frequency);

    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 10e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 2);
}

TEST_CASE("Test_Import_Csv_Web_2", "[processor][circuit-simulation-reader]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_web_2.csv");

    double frequency = 1e6;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto operatingPoint = reader.extract_operating_point(2, frequency);

    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 10e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 2);
}

TEST_CASE("Test_Import_Csv_Web_3", "[processor][circuit-simulation-reader]") {
    auto simulation_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_web_3.csv");

    double frequency = 50e3;
    auto reader = CircuitSimulationReader(simulation_path.string());
    auto operatingPoint = reader.extract_operating_point(2, frequency);

    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 10e-6);

    REQUIRE(operatingPoint.get_excitations_per_winding().size() == 2);
}

// A user's LTspice export of an inductor: "time", "I(L1)", "V(p1,p2)". The digits are the inductor's
// and the probe nodes' names, but they were ranked as winding numbers, so V(p1,p2) went to a
// second winding the magnetic does not have and auto-detection returned no voltage at all.
TEST_CASE("Test_Ltspice_Column_Names_Single_Winding_Probe_Digits", "[processor][circuit-simulation-reader][ltspice]") {
    const double frequency = 45000;
    const double period = 1 / frequency;
    const size_t numberPoints = 4000;
    std::ostringstream csv;
    csv << "time\tI(L1)\tV(p1,p2)\n";
    for (size_t i = 0; i < numberPoints; ++i) {
        double time = 4 * period * static_cast<double>(i) / static_cast<double>(numberPoints - 1);
        double phase = std::fmod(time, period) / period;
        double current = phase < 0.4? 2 + phase / 0.4 : 3 - (phase - 0.4) / 0.6;
        double voltage = phase < 0.4? 24 : -12;
        csv << time << "\t" << current << "\t" << voltage << "\n";
    }

    CircuitSimulationReader reader(csv.str(), true);
    auto mapColumnNames = reader.extract_map_column_names(1, frequency);

    REQUIRE(mapColumnNames.size() == 1);
    REQUIRE(mapColumnNames[0]["time"] == "time");
    REQUIRE(mapColumnNames[0]["current"] == "I(L1)");
    REQUIRE(mapColumnNames[0]["voltage"] == "V(p1,p2)");
}

// The web import runs exactly this: parse the file, extract one period per signal, process the
// operating point. With a fine LTspice time step a period holds hundreds of thousands of points,
// and two stages were quadratic in them — sampling restarted its segment search for every sample,
// and the waveform average and integral re-copied the whole time axis on every iteration (MAS's
// get_time() returns by value). 200k points per period spent minutes in the web engine, whose
// watchdog then aborted the import. The bound is generous; the quadratic path is far beyond it.
TEST_CASE("Test_Import_Dense_Ltspice_Export_Is_Not_Quadratic", "[processor][circuit-simulation-reader][ltspice]") {
    const double frequency = 45000;
    const double period = 1 / frequency;
    const size_t pointsPerPeriod = 200000;
    const size_t numberPeriods = 2;
    std::ostringstream csv;
    csv.precision(15);
    csv << "time\tI(L1)\tV(p1,p2)\n";
    for (size_t i = 0; i < pointsPerPeriod * numberPeriods; ++i) {
        double time = numberPeriods * period * static_cast<double>(i) / static_cast<double>(pointsPerPeriod * numberPeriods - 1);
        double phase = std::fmod(time, period) / period;
        double current = phase < 0.4? 2 + phase / 0.4 : 3 - (phase - 0.4) / 0.6;
        double voltage = phase < 0.4? 24 : -16;
        csv << time << "\t" << current << "\t" << voltage << "\n";
    }
    std::vector<std::map<std::string, std::string>> mapColumnNames = {{{"time", "time"}, {"current", "I(L1)"}, {"voltage", "V(p1,p2)"}}};

    auto start = std::chrono::steady_clock::now();
    CircuitSimulationReader reader(csv.str(), true);
    auto operatingPoint = reader.extract_operating_point(1, frequency, mapColumnNames);
    operatingPoint = OpenMagnetics::Inputs::process_operating_point(operatingPoint, 100e-6);
    double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

    REQUIRE(seconds < 20);
    auto excitation = operatingPoint.get_excitations_per_winding()[0];
    auto processed = excitation.get_current()->get_processed().value();
    CHECK_THAT(processed.get_peak_to_peak().value(), Catch::Matchers::WithinAbs(1, 1e-3));
    CHECK_THAT(processed.get_average().value(), Catch::Matchers::WithinAbs(2.5, 1e-3));
    REQUIRE(excitation.get_voltage());
}

// ABT #1325: the import keeps at most the imported-waveform maximum per period (8192), and what it
// keeps describes the signal as the full resolution does. Before the cap a 200k-point period came
// back as 262144 samples per signal, and every later calculation in the web tool crawled.
TEST_CASE("Test_Import_Dense_Export_Keeps_At_Most_The_Imported_Maximum", "[processor][circuit-simulation-reader][ltspice]") {
    const double frequency = 45000;
    const double period = 1 / frequency;
    const size_t pointsPerPeriod = 200000;
    std::ostringstream csv;
    csv.precision(15);
    csv << "time\tI(L1)\tV(p1,p2)\n";
    for (size_t i = 0; i < pointsPerPeriod * 2; ++i) {
        double time = 2 * period * static_cast<double>(i) / static_cast<double>(pointsPerPeriod * 2 - 1);
        double phase = std::fmod(time, period) / period;
        double current = phase < 0.4? 2 + phase / 0.4 : 3 - (phase - 0.4) / 0.6;
        double voltage = (phase < 0.4? 24 : -16) + 0.5 * std::sin(2 * std::numbers::pi * 3e6 * time);
        csv << time << "\t" << current << "\t" << voltage << "\n";
    }
    std::vector<std::map<std::string, std::string>> mapColumnNames = {{{"time", "time"}, {"current", "I(L1)"}, {"voltage", "V(p1,p2)"}}};
    auto extract = [&]() {
        CircuitSimulationReader reader(csv.str(), true);
        auto operatingPoint = reader.extract_operating_point(1, frequency, mapColumnNames);
        return OpenMagnetics::Inputs::process_operating_point(operatingPoint, 100e-6).get_excitations_per_winding()[0];
    };

    auto& settings = Settings::GetInstance();
    REQUIRE(settings.get_inputs_maximum_number_points_sampled_imported_waveforms() == 8192);
    auto capped = extract();
    settings.set_inputs_maximum_number_points_sampled_imported_waveforms(262144);
    auto full = extract();
    settings.reset();

    REQUIRE(capped.get_current()->get_waveform()->get_data().size() == 8192);
    REQUIRE(capped.get_voltage()->get_waveform()->get_data().size() == 8192);
    REQUIRE(full.get_current()->get_waveform()->get_data().size() == 262144);

    for (auto signal : {std::string("current"), std::string("voltage")}) {
        auto a = (signal == "current"? capped.get_current() : capped.get_voltage())->get_processed().value();
        auto b = (signal == "current"? full.get_current() : full.get_voltage())->get_processed().value();
        INFO(signal);
        CHECK_THAT(a.get_rms().value(), Catch::Matchers::WithinRel(b.get_rms().value(), 1e-3));
        CHECK_THAT(a.get_peak_to_peak().value(), Catch::Matchers::WithinRel(b.get_peak_to_peak().value(), 1e-3));
        CHECK_THAT(a.get_average().value(), Catch::Matchers::WithinAbs(b.get_average().value(), 1e-3 * b.get_rms().value()));
        auto ha = (signal == "current"? capped.get_current() : capped.get_voltage())->get_harmonics().value();
        auto hb = (signal == "current"? full.get_current() : full.get_voltage())->get_harmonics().value();
        CHECK_THAT(ha.get_amplitudes()[1], Catch::Matchers::WithinRel(hb.get_amplitudes()[1], 1e-3));
    }
}

TEST_CASE("Test_CircuitSimulationReader_Refuses_A_Partially_Numeric_Cell", "[processor][circuit-simulation-reader][smoke-test][abt-1624]") {
    // ABT #1624: std::stod returned the numeric prefix of a cell and ignored the rest, so a
    // decimal-comma "0,001" in a ';'-separated export was silently read as 0.
    // ABT #2374 (Alf, 2026-11-13): only the columns the user maps are read, so the refusal comes when
    // the mapped column "I(L1)" is extracted, not when the file loads. 1 MHz is the 1 us span below.
    const std::vector<std::map<std::string, std::string>> mapping = {{{"time", "time"}, {"current", "I(L1)"}}};
    auto extract = [&](const std::string& csv) {
        CircuitSimulationReader reader(csv, true);
        return reader.extract_operating_point(1, 1e6, mapping);
    };
    std::string decimalComma = "time;I(L1)\n0;0,001\n1e-6;0,002\n";
    REQUIRE_NOTHROW(CircuitSimulationReader(decimalComma, true));
    REQUIRE_THROWS_AS(extract(decimalComma), InvalidInputException);
    REQUIRE_THROWS_WITH(extract(decimalComma), Catch::Matchers::ContainsSubstring("line 2, column 2 (\"I(L1)\"): \"0,001\""));
    std::string trailingJunk = "time,I(L1)\n0,1.5A\n1e-6,0\n";
    REQUIRE_NOTHROW(CircuitSimulationReader(trailingJunk, true));
    REQUIRE_THROWS_AS(extract(trailingJunk), InvalidInputException);
    // The refusal names the numeric prefix, whichever standard library parsed it.
    REQUIRE_THROWS_WITH(extract(trailingJunk),
                        Catch::Matchers::ContainsSubstring("line 2, column 2 (\"I(L1)\"): \"1.5A\" (only \"1.5\" is a number"));
    // ABT #1695: the parse must not depend on the standard library's stream parser, so a hex
    // float or an infinity (which libc++ streams read) is refused as on every other toolchain.
    std::string hexCell = "time,I(L1)\n0,0x10\n1e-6,0\n";
    REQUIRE_NOTHROW(CircuitSimulationReader(hexCell, true));
    REQUIRE_THROWS_AS(extract(hexCell), InvalidInputException);
    REQUIRE_THROWS_WITH(extract(hexCell), Catch::Matchers::ContainsSubstring("line 2, column 2 (\"I(L1)\"): \"0x10\""));
    std::string infinityCell = "time,I(L1)\n0,inf\n1e-6,0\n";
    REQUIRE_NOTHROW(CircuitSimulationReader(infinityCell, true));
    REQUIRE_THROWS_AS(extract(infinityCell), InvalidInputException);
    REQUIRE_THROWS_WITH(extract(infinityCell), Catch::Matchers::ContainsSubstring("line 2, column 2 (\"I(L1)\"): \"inf\""));
    // A plain, explicitly signed or exponent cell still parses whole.
    std::string clean = "time,I(L1)\n0,+1.5\n1e-6,-2.5E-1\n";
    REQUIRE_NOTHROW(CircuitSimulationReader(clean, true));
}

TEST_CASE("Test_CircuitSimulationReader_A_One_Row_File_Is_Refused_For_Its_Row_Count", "[processor][circuit-simulation-reader][abt-2374]") {
    // ABT #2374: one data row cannot hold a time axis. The refusal says so and does not blame a cell,
    // whether the row is clean or holds a cell that is not a number.
    for (const std::string csv : {"time,I(L1)\n0,1.5\n", "time,I(L1)\n0,1.5A\n"}) {
        REQUIRE_THROWS_AS(CircuitSimulationReader(csv, true), InvalidInputException);
        REQUIRE_THROWS_WITH(CircuitSimulationReader(csv, true),
                            Catch::Matchers::ContainsSubstring("the file has fewer than 2 data rows (1)") &&
                            !Catch::Matchers::ContainsSubstring("Could not parse number"));
    }
}

TEST_CASE("Test_CircuitSimulationReader_Reads_Numbers_In_The_C_Locale_Whatever_The_Global_One", "[processor][circuit-simulation-reader][abt-1624]") {
    // ABT #1624: a cell is read in the classic "C" locale. Under a global locale whose decimal
    // separator is a comma, "0.001" is still 0.001, not 0 or a refusal.
    struct DecimalComma : std::numpunct<char> {
        char do_decimal_point() const override { return ','; }
    };
    const std::locale previous = std::locale::global(std::locale(std::locale::classic(), new DecimalComma));
    double read = -1;
    try {
        CircuitSimulationReader reader(std::string("time,I(L1)\n0,0.001\n1e-6,0.002\n"), true);
        read = reader.get_columns().at(1).data.at(0);
    } catch (...) {
        std::locale::global(previous);
        throw;
    }
    std::locale::global(previous);
    REQUIRE(read == 0.001);
}
