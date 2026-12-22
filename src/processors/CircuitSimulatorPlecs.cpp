#include "processors/CircuitSimulatorInterface.h"
#include "physical_models/WindingLosses.h"
#include <sstream>
#include <iomanip>
#include <cmath>
#include <array>

namespace OpenMagnetics {

// Base64 encoding for PLECS InitializationCommands
std::string CircuitSimulatorExporterPlecsModel::encode_init_commands(const std::string& plainText) {
    static const char table[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string encoded;
    encoded.reserve(((plainText.size() + 2) / 3) * 4);

    for (size_t i = 0; i < plainText.size(); i += 3) {
        uint32_t n = static_cast<uint8_t>(plainText[i]) << 16;
        if (i + 1 < plainText.size()) n |= static_cast<uint8_t>(plainText[i + 1]) << 8;
        if (i + 2 < plainText.size()) n |= static_cast<uint8_t>(plainText[i + 2]);

        encoded += table[(n >> 18) & 0x3F];
        encoded += table[(n >> 12) & 0x3F];
        encoded += (i + 1 < plainText.size()) ? table[(n >> 6) & 0x3F] : '=';
        encoded += (i + 2 < plainText.size()) ? table[n & 0x3F] : '=';
    }

    // Split into 76-char lines with PLECS quoting
    std::string result;
    bool first = true;
    for (size_t i = 0; i < encoded.size(); i += 76) {
        std::string chunk = encoded.substr(i, 76);
        if (first) {
            result += "  InitializationCommands base64 \"" + chunk + "\"\n";
            first = false;
        } else {
            result += "\"" + chunk + "\"\n";
        }
    }
    return result;
}

std::string CircuitSimulatorExporterPlecsModel::emit_header(const std::string& name) {
    std::ostringstream ss;
    ss << "Plecs {\n";
    ss << "  Name          \"" << name << "\"\n";
    ss << "  Version       \"4.7\"\n";
    ss << "  CircuitModel  \"ContStateSpace\"\n";
    ss << "  StartTime     \"0.0\"\n";
    ss << "  TimeSpan      \"tsim\"\n";
    ss << "  Timeout       \"\"\n";
    ss << "  Solver        \"dopri\"\n";
    ss << "  MaxStep       \"1\"\n";
    ss << "  InitStep      \"1\"\n";
    ss << "  FixedStep     \"1e-3\"\n";
    ss << "  Refine        \"1\"\n";
    ss << "  ZCStepSize    \"1e-9\"\n";
    ss << "  RelTol        \"1e-3\"\n";
    ss << "  AbsTol        \"-1\"\n";
    ss << "  TurnOnThreshold \"0\"\n";
    ss << "  SyncFixedStepTasks \"2\"\n";
    ss << "  UseSingleCommonBaseRate \"2\"\n";
    ss << "  LossVariableLimitExceededMsg \"3\"\n";
    ss << "  NegativeSwitchLossMsg \"2\"\n";
    ss << "  DivisionByZeroMsg \"2\"\n";
    ss << "  StiffnessDetectionMsg \"2\"\n";
    ss << "  MaxConsecutiveZCs \"10000\"\n";
    ss << "  AlgebraicLoopWithStateMachineMsg \"2\"\n";
    ss << "  AssertionAction \"1\"\n";
    return ss.str();
}

std::string CircuitSimulatorExporterPlecsModel::emit_footer() {
    std::ostringstream ss;
    ss << "  InitialState  \"1\"\n";
    ss << "  SystemState   \"\"\n";
    ss << "  TaskingMode   \"1\"\n";
    ss << "  TaskConfigurations \"\"\n";
    ss << "  CodeGenParameterInlining \"2\"\n";
    ss << "  CodeGenFloatingPointFormat \"2\"\n";
    ss << "  CodeGenAbsTimeUsageMsg \"3\"\n";
    ss << "  CodeGenBaseName \"\"\n";
    ss << "  CodeGenOutputDir \"\"\n";
    ss << "  CodeGenExtraOpts \"\"\n";
    ss << "  CodeGenTarget \"Generic\"\n";
    ss << "  CodeGenTargetSettings \"\"\n";
    ss << "  ExtendedMatrixPrecision \"1\"\n";
    ss << "  MatrixSignificanceCheck \"2\"\n";
    ss << "  EnableStateSpaceSplitting \"2\"\n";
    ss << "  DisplayStateSpaceSplitting \"1\"\n";
    ss << "  DiscretizationMethod \"2\"\n";
    ss << "  ExternalModeSettings \"\"\n";
    ss << "  AlgebraicLoopMethod \"1\"\n";
    ss << "  AlgebraicLoopTolerance \"1e-6\"\n";
    ss << "  ScriptsDialogGeometry \"\"\n";
    ss << "  ScriptsDialogSplitterPos \"0\"\n";
    return ss.str();
}

std::string CircuitSimulatorExporterPlecsModel::emit_schematic_header() {
    std::ostringstream ss;
    ss << "  Schematic {\n";
    ss << "    Location      [400, 200; 1300, 900]\n";
    ss << "    ZoomFactor    1\n";
    ss << "    SliderPosition [0, 0]\n";
    ss << "    ShowBrowser   off\n";
    ss << "    BrowserWidth  100\n";
    return ss.str();
}

std::string CircuitSimulatorExporterPlecsModel::emit_schematic_footer() {
    return "  }\n}\n";
}

std::string CircuitSimulatorExporterPlecsModel::emit_magnetic_interface(
    const std::string& name, const std::string& turnsVar, int polarity,
    std::vector<int> position, const std::string& direction, bool flipped) {
    std::ostringstream ss;
    ss << "    Component {\n";
    ss << "      Type          MagneticInterface\n";
    ss << "      Name          \"" << name << "\"\n";
    ss << "      Show          off\n";
    ss << "      Position      [" << position[0] << ", " << position[1] << "]\n";
    ss << "      Direction     " << direction << "\n";
    ss << "      Flipped       " << (flipped ? "on" : "off") << "\n";
    ss << "      LabelPosition east\n";
    ss << "      Parameter {\n";
    ss << "        Variable      \"n\"\n";
    ss << "        Value         \"" << turnsVar << "\"\n";
    ss << "        Show          off\n";
    ss << "      }\n";
    ss << "      Parameter {\n";
    ss << "        Variable      \"Polarity\"\n";
    ss << "        Value         \"" << polarity << "\"\n";
    ss << "        Show          off\n";
    ss << "      }\n";
    ss << "    }\n";
    return ss.str();
}

std::string CircuitSimulatorExporterPlecsModel::emit_p_sat(
    const std::string& name, const std::string& areaVar, const std::string& lengthVar,
    const std::string& muRVar, const std::string& bSatVar,
    std::vector<int> position, const std::string& direction, bool flipped) {
    std::ostringstream ss;
    ss << "    Component {\n";
    ss << "      Type          Reference\n";
    ss << "      SrcComponent  \"Components/Magnetic/Components/P_sat\"\n";
    ss << "      Name          \"" << name << "\"\n";
    ss << "      Show          off\n";
    ss << "      Position      [" << position[0] << ", " << position[1] << "]\n";
    ss << "      Direction     " << direction << "\n";
    ss << "      Flipped       " << (flipped ? "on" : "off") << "\n";
    ss << "      LabelPosition east\n";
    ss << "      Frame         [-8, -15; 8, 15]\n";
    ss << "      Parameter {\n        Variable      \"fitting\"\n        Value         \"1\"\n        Show          off\n      }\n";
    ss << "      Parameter {\n        Variable      \"A\"\n        Value         \"" << areaVar << "\"\n        Show          off\n      }\n";
    ss << "      Parameter {\n        Variable      \"l\"\n        Value         \"" << lengthVar << "\"\n        Show          off\n      }\n";
    ss << "      Parameter {\n        Variable      \"mu_r_unsat\"\n        Value         \"" << muRVar << "\"\n        Show          off\n      }\n";
    ss << "      Parameter {\n        Variable      \"mu_r_sat\"\n        Value         \"1\"\n        Show          off\n      }\n";
    ss << "      Parameter {\n        Variable      \"B_sat\"\n        Value         \"" << bSatVar << "\"\n        Show          off\n      }\n";
    ss << "      Parameter {\n        Variable      \"F_init\"\n        Value         \"0\"\n        Show          off\n      }\n";
    ss << "      Terminal {\n        Type          MagneticPort\n        Position      [0, -20]\n        Direction     up\n      }\n";
    ss << "      Terminal {\n        Type          MagneticPort\n        Position      [0, 20]\n        Direction     down\n      }\n";
    ss << "    }\n";
    return ss.str();
}

std::string CircuitSimulatorExporterPlecsModel::emit_p_air(
    const std::string& name, const std::string& areaVar, const std::string& lengthVar,
    std::vector<int> position, const std::string& direction, bool flipped) {
    std::ostringstream ss;
    ss << "    Component {\n";
    ss << "      Type          Reference\n";
    ss << "      SrcComponent  \"Components/Magnetic/Components/P_air\"\n";
    ss << "      Name          \"" << name << "\"\n";
    ss << "      Show          off\n";
    ss << "      Position      [" << position[0] << ", " << position[1] << "]\n";
    ss << "      Direction     " << direction << "\n";
    ss << "      Flipped       " << (flipped ? "on" : "off") << "\n";
    ss << "      LabelPosition east\n";
    ss << "      Frame         [-8, -10; 8, 10]\n";
    ss << "      Parameter {\n        Variable      \"A\"\n        Value         \"" << areaVar << "\"\n        Show          off\n      }\n";
    ss << "      Parameter {\n        Variable      \"l\"\n        Value         \"" << lengthVar << "\"\n        Show          off\n      }\n";
    ss << "      Parameter {\n        Variable      \"F_init\"\n        Value         \"0\"\n        Show          off\n      }\n";
    ss << "      Terminal {\n        Type          MagneticPort\n        Position      [0, -15]\n        Direction     up\n      }\n";
    ss << "      Terminal {\n        Type          MagneticPort\n        Position      [0, 15]\n        Direction     down\n      }\n";
    ss << "    }\n";
    return ss.str();
}

std::string CircuitSimulatorExporterPlecsModel::emit_ac_voltage_source(
    const std::string& name, std::vector<int> position) {
    std::ostringstream ss;
    ss << "    Component {\n";
    ss << "      Type          ACVoltageSource\n";
    ss << "      Name          \"" << name << "\"\n";
    ss << "      Show          on\n";
    ss << "      Position      [" << position[0] << ", " << position[1] << "]\n";
    ss << "      Direction     down\n";
    ss << "      Flipped       on\n";
    ss << "      LabelPosition east\n";
    ss << "      Parameter {\n        Variable      \"V\"\n        Value         \"V_p\"\n        Show          off\n      }\n";
    ss << "      Parameter {\n        Variable      \"w\"\n        Value         \"2*pi*f_sin\"\n        Show          off\n      }\n";
    ss << "      Parameter {\n        Variable      \"phi\"\n        Value         \"0\"\n        Show          off\n      }\n";
    ss << "    }\n";
    return ss.str();
}

std::string CircuitSimulatorExporterPlecsModel::emit_resistor(
    const std::string& name, const std::string& valueVar, std::vector<int> position) {
    std::ostringstream ss;
    ss << "    Component {\n";
    ss << "      Type          Resistor\n";
    ss << "      Name          \"" << name << "\"\n";
    ss << "      Show          on\n";
    ss << "      Position      [" << position[0] << ", " << position[1] << "]\n";
    ss << "      Direction     up\n";
    ss << "      Flipped       off\n";
    ss << "      LabelPosition east\n";
    ss << "      Parameter {\n        Variable      \"R\"\n        Value         \"" << valueVar << "\"\n        Show          off\n      }\n";
    ss << "    }\n";
    return ss.str();
}

std::string CircuitSimulatorExporterPlecsModel::emit_scope(
    const std::string& name, std::vector<int> position) {
    std::ostringstream ss;
    ss << "    Component {\n";
    ss << "      Type          Scope\n";
    ss << "      Name          \"" << name << "\"\n";
    ss << "      Show          on\n";
    ss << "      Position      [" << position[0] << ", " << position[1] << "]\n";
    ss << "      Direction     up\n";
    ss << "      Flipped       off\n";
    ss << "      LabelPosition south\n";
    ss << "      Location      [588, 348; 938, 595]\n";
    ss << "      State         \"\"\n";
    ss << "      SavedViews    \"\"\n";
    ss << "      HeaderState   \"\"\n";
    ss << "      PlotPalettes  \"\"\n";
    ss << "      Axes          \"1\"\n";
    ss << "      TimeRange     \"0.0\"\n";
    ss << "      ScrollingMode \"1\"\n";
    ss << "      SingleTimeAxis \"1\"\n";
    ss << "      Open          \"0\"\n";
    ss << "      Ts            \"-1\"\n";
    ss << "      SampleLimit   \"0\"\n";
    ss << "      XAxisLabel    \"Time / s\"\n";
    ss << "      ShowLegend    \"1\"\n";
    ss << "      Axis {\n";
    ss << "        Name          \"\"\n";
    ss << "        AutoScale     1\n";
    ss << "        MinValue      0\n";
    ss << "        MaxValue      1\n";
    ss << "        Signals       {}\n";
    ss << "        SignalTypes   [ ]\n";
    ss << "        Untangle      0\n";
    ss << "        KeepBaseline  off\n";
    ss << "        BaselineValue 0\n";
    ss << "      }\n";
    ss << "      Fourier {\n";
    ss << "        SingleXAxis       on\n";
    ss << "        AxisLabel         \"Frequency / Hz\"\n";
    ss << "        Scaling           0\n";
    ss << "        PhaseDisplay      0\n";
    ss << "        ShowFourierLegend off\n";
    ss << "        Axis {\n";
    ss << "          Name          \"\"\n";
    ss << "          AutoScale     1\n";
    ss << "          MinValue      0\n";
    ss << "          MaxValue      1\n";
    ss << "          Signals       {}\n";
    ss << "          Untangle      0\n";
    ss << "          KeepBaseline  off\n";
    ss << "          BaselineValue 0\n";
    ss << "        }\n";
    ss << "      }\n";
    ss << "    }\n";
    return ss.str();
}

std::string CircuitSimulatorExporterPlecsModel::emit_probe(
    const std::string& name, std::vector<int> position,
    const std::vector<std::pair<std::string, std::string>>& probes) {
    std::ostringstream ss;
    ss << "    Component {\n";
    ss << "      Type          PlecsProbe\n";
    ss << "      Name          \"" << name << "\"\n";
    ss << "      Show          on\n";
    ss << "      Position      [" << position[0] << ", " << position[1] << "]\n";
    ss << "      Direction     right\n";
    ss << "      Flipped       off\n";
    ss << "      LabelPosition south\n";
    for (const auto& [component, signal] : probes) {
        ss << "      Probe {\n";
        ss << "        Component     \"" << component << "\"\n";
        ss << "        Path          \"\"\n";
        ss << "        Signals       {\"" << signal << "\"}\n";
        ss << "      }\n";
    }
    ss << "    }\n";
    return ss.str();
}

std::string CircuitSimulatorExporterPlecsModel::emit_connection(
    const std::string& type,
    const std::string& srcComponent, int srcTerminal,
    const std::string& dstComponent, int dstTerminal,
    std::vector<std::vector<int>> points) {
    std::ostringstream ss;
    ss << "    Connection {\n";
    ss << "      Type          " << type << "\n";
    ss << "      SrcComponent  \"" << srcComponent << "\"\n";
    ss << "      SrcTerminal   " << srcTerminal << "\n";
    if (!points.empty()) {
        // One matrix, a row per point: "Points [x0, y0; x1, y1]". A bracket per point,
        // "[x0, y0]; [x1, y1]", is a syntax error in PLECS (ABT #2369, web bug report #195).
        ss << "      Points        [";
        for (size_t i = 0; i < points.size(); ++i) {
            if (points[i].size() != 2) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT,
                    "PLECS connection from " + srcComponent + " to " + dstComponent + ": point " + std::to_string(i) +
                    " has " + std::to_string(points[i].size()) + " coordinates, not 2");
            }
            if (i > 0) ss << "; ";
            ss << points[i][0] << ", " << points[i][1];
        }
        ss << "]\n";
    }
    ss << "      DstComponent  \"" << dstComponent << "\"\n";
    ss << "      DstTerminal   " << dstTerminal << "\n";
    ss << "    }\n";
    return ss.str();
}

namespace {

// The column the windings sit on: the one at x = 0.
size_t plecs_wound_column_index(const std::vector<ColumnElement>& columns) {
    for (size_t ci = 0; ci < columns.size(); ++ci) {
        if (columns[ci].get_coordinates()[0] == 0) return ci;
    }
    throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
        "PLECS export: none of the core's " + std::to_string(columns.size()) + " columns stands at x = 0, where the windings are");
}

// Names a return leg in the exported circuit: "left" / "right", numbered when a side has more than one.
std::string plecs_return_leg_name(const std::vector<ColumnElement>& columns, size_t index) {
    const bool left = columns[index].get_coordinates()[0] < 0;
    size_t sameSide = 0;
    size_t position = 0;
    const size_t wound = plecs_wound_column_index(columns);
    for (size_t ci = 0; ci < columns.size(); ++ci) {
        if (ci == wound || (columns[ci].get_coordinates()[0] < 0) != left) continue;
        if (ci == index) position = sameSide;
        ++sameSide;
    }
    std::string name = left ? "left" : "right";
    return sameSide > 1 ? name + std::to_string(position) : name;
}

}  // namespace

void CircuitSimulatorExporterPlecsModel::build_physical_init(
    std::ostringstream& init, Core& core,
    const std::vector<Winding>& windings,
    const std::vector<ColumnElement>& columns,
    double temperature) {

    size_t numWindings = windings.size();
    init << "mu_0 = 4*pi*1e-7;\n\n";

    // Winding turns
    for (size_t i = 0; i < numWindings; ++i) {
        std::string varName = (numWindings == 1) ? "n_turns" : "n_w" + std::to_string(i);
        init << varName << " = " << windings[i].get_number_turns() << ";\n";
    }
    init << "\n";

    // Core parameters
    double mu_r = core.get_initial_permeability(temperature);
    init << "mu_r = " << mu_r << ";\n";
    double bSat = core.get_magnetic_flux_density_saturation(temperature, false);
    init << "B_sat = " << bSat << ";\n\n";

    bool isMultiColumn = columns.size() > 1;
    if (isMultiColumn) {
        // Each return leg closes the loop of the wound column, so the wound column and any one of them make up the
        // effective length: the leg takes what the wound column leaves, the plates included.
        const size_t wound = plecs_wound_column_index(columns);
        const double returnLength = core.get_effective_length() - columns[wound].get_height();
        if (!(returnLength > 0)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "PLECS export: the core's effective length, " + std::to_string(core.get_effective_length() * 1e3) +
                " mm, is not longer than its wound column, " + std::to_string(columns[wound].get_height() * 1e3) + " mm");
        }
        init << "A_center = " << columns[wound].get_area() << ";\n";
        init << "l_center = " << columns[wound].get_height() << ";\n";
        for (size_t ci = 0; ci < columns.size(); ++ci) {
            if (ci == wound) continue;
            const std::string leg = plecs_return_leg_name(columns, ci);
            init << "A_" << leg << " = " << columns[ci].get_area() << ";\n";
            init << "l_" << leg << " = " << returnLength << ";\n";
        }
    } else {
        init << "A_e = " << core.get_effective_area() << ";\n";
        init << "l_e = " << core.get_effective_length() << ";\n";
    }
    init << "\n";

    // Air gap parameters per column
    for (size_t ci = 0; ci < columns.size(); ++ci) {
        auto gapsInColumn = core.find_gaps_by_column(columns[ci]);
        for (size_t gi = 0; gi < gapsInColumn.size(); ++gi) {
            if (gapsInColumn[gi].get_length() <= 0) continue;
            std::string gapId = "gap_c" + std::to_string(ci) + "_g" + std::to_string(gi);
            init << "l_" << gapId << " = " << gapsInColumn[gi].get_length() << ";\n";
            double gapArea = gapsInColumn[gi].get_area().has_value()
                ? gapsInColumn[gi].get_area().value()
                : core.get_effective_area();
            init << "A_" << gapId << " = " << gapArea << ";\n";
        }
    }
    init << "\n";
}

void CircuitSimulatorExporterPlecsModel::build_magnetic_schematic(
    std::ostringstream& init, std::ostringstream& schematic,
    Core& core,
    const std::vector<Winding>& windings,
    const std::vector<ColumnElement>& columns,
    bool isMultiColumn, int yBase) {

    const int magX = 440;
    const int pSatX = 405;
    const int ySpacing = 60;
    size_t numWindings = windings.size();

    if (!isMultiColumn) {
        // ============ SINGLE-COLUMN TOPOLOGY ============
        int primaryIndex = 0;
        int secondaryIndex = 0;
        for (size_t i = 0; i < numWindings; ++i) {
            std::string miName = "MagInt_w" + std::to_string(i);
            std::string turnsVar = (numWindings == 1) ? "n_turns" : "n_w" + std::to_string(i);
            if (windings[i].get_isolation_side() == IsolationSide::PRIMARY) {
                int yPos = yBase + primaryIndex * ySpacing;
                schematic << emit_magnetic_interface(miName, turnsVar, 1, {magX, yPos}, "up", false);
                ++primaryIndex;
            } else {
                int yPos = yBase - (secondaryIndex + 1) * ySpacing;
                schematic << emit_magnetic_interface(miName, turnsVar, 1, {magX, yPos}, "down", true);
                ++secondaryIndex;
            }
        }

        schematic << emit_p_sat("P_satCore", "A_e", "l_e", "mu_r", "B_sat",
                                {pSatX, yBase - 50}, "up", false);

        auto gapsInColumn = core.find_gaps_by_column(columns[0]);
        int gapY = yBase + static_cast<int>(numWindings) * ySpacing + 10;
        int gapCount = 0;
        std::vector<std::string> emittedGapNames;
        for (size_t gi = 0; gi < gapsInColumn.size(); ++gi) {
            if (gapsInColumn[gi].get_length() <= 0) continue;
            std::string gapId = "gap_c0_g" + std::to_string(gi);
            schematic << emit_p_air("P_air_" + gapId, "A_" + gapId, "l_" + gapId,
                                    {magX, gapY + gapCount * 40}, "up", true);
            emittedGapNames.push_back("P_air_" + gapId);
            gapCount++;
        }
        // Magnetic connections
        for (size_t i = 0; i + 1 < numWindings; ++i) {
            schematic << emit_connection("Magnetic", "MagInt_w" + std::to_string(i), 3,
                                         "MagInt_w" + std::to_string(i + 1), 4);
        }
        std::string topMI = (numWindings > 1) ? "MagInt_w" + std::to_string(numWindings - 1) : "MagInt_w0";
        int topMagY = yBase - 80;
        schematic << emit_connection("Magnetic", "P_satCore", 1, topMI, 3,
                                     {{pSatX, topMagY}, {magX, topMagY}});
        // Chain consecutive gaps in series (port 2 of one to port 1 of the next);
        // previously only the first and last gap were connected, leaving the
        // intermediate gap terminals of distributed-gap cores floating.
        for (size_t i = 0; i + 1 < emittedGapNames.size(); ++i) {
            schematic << emit_connection("Magnetic", emittedGapNames[i], 2, emittedGapNames[i + 1], 1);
        }
        const int bottomY = gapY + std::max(gapCount - 1, 0) * 40 + 30;
        if (emittedGapNames.empty()) {
            // An ungapped core is closed by its own material: no air element (ABT #3892).
            schematic << emit_connection("Magnetic", "MagInt_w0", 4, "P_satCore", 2,
                                         {{magX, bottomY}, {pSatX, bottomY}});
        }
        else {
            schematic << emit_connection("Magnetic", emittedGapNames.back(), 2, "MagInt_w0", 4);
            schematic << emit_connection("Magnetic", emittedGapNames.front(), 1, "P_satCore", 2,
                                         {{magX, bottomY}, {pSatX, bottomY}});
        }
    } else {
        // ============ MULTI-COLUMN (E-CORE) TOPOLOGY ============
        const size_t centerColIdx = plecs_wound_column_index(columns);

        int primaryIndex = 0;
        int secondaryIndex = 0;
        for (size_t i = 0; i < numWindings; ++i) {
            std::string miName = "MagInt_w" + std::to_string(i);
            std::string turnsVar = (numWindings == 1) ? "n_turns" : "n_w" + std::to_string(i);
            if (windings[i].get_isolation_side() == IsolationSide::PRIMARY) {
                int yPos = yBase + primaryIndex * ySpacing;
                schematic << emit_magnetic_interface(miName, turnsVar, 1, {magX, yPos}, "up", false);
                ++primaryIndex;
            } else {
                int yPos = yBase - (secondaryIndex + 1) * ySpacing;
                schematic << emit_magnetic_interface(miName, turnsVar, 1, {magX, yPos}, "down", true);
                ++secondaryIndex;
            }
        }

        schematic << emit_p_sat("P_satCenter", "A_center", "l_center", "mu_r", "B_sat",
                                {magX, yBase + static_cast<int>(numWindings) * ySpacing + 20}, "up", false);

        auto centerGaps = core.find_gaps_by_column(columns[centerColIdx]);
        std::vector<std::string> centerGapNames;
        int centerGapY = yBase - 20;
        for (size_t gi = 0; gi < centerGaps.size(); ++gi) {
            if (centerGaps[gi].get_length() <= 0) continue;
            std::string gapId = "gap_c" + std::to_string(centerColIdx) + "_g" + std::to_string(gi);
            schematic << emit_p_air("P_air_" + gapId, "A_" + gapId, "l_" + gapId,
                                    {magX, centerGapY - static_cast<int>(centerGapNames.size()) * 40}, "up", true);
            centerGapNames.push_back("P_air_" + gapId);
        }
        for (size_t i = 0; i + 1 < centerGapNames.size(); ++i) {
            schematic << emit_connection("Magnetic", centerGapNames[i], 1, centerGapNames[i + 1], 2);
        }

        // Magnetic connections
        for (size_t i = 0; i + 1 < numWindings; ++i) {
            schematic << emit_connection("Magnetic", "MagInt_w" + std::to_string(i), 3,
                                         "MagInt_w" + std::to_string(i + 1), 4);
        }
        std::string topMI = (numWindings > 1) ? "MagInt_w" + std::to_string(numWindings - 1) : "MagInt_w0";
        schematic << emit_connection("Magnetic", "P_satCenter", 1, "MagInt_w0", 4);
        // The end of the wound column the return legs leave from: its last gap, or the windings themselves.
        std::string columnEnd = topMI;
        int columnEndTerminal = 3;
        if (!centerGapNames.empty()) {
            schematic << emit_connection("Magnetic", centerGapNames.front(), 2, topMI, 3);
            columnEnd = centerGapNames.back();
            columnEndTerminal = 1;
        }

        // One branch per return leg the core has, with the gaps of that leg in series (ABT #3891, #3893).
        const int topNodeY = yBase - 50;
        const int bottomNodeY = yBase + static_cast<int>(numWindings) * ySpacing + 60;
        int legsLeft = 0;
        int legsRight = 0;
        for (size_t ci = 0; ci < columns.size(); ++ci) {
            if (ci == centerColIdx) continue;
            const std::string leg = plecs_return_leg_name(columns, ci);
            const bool isLeft = columns[ci].get_coordinates()[0] < 0;
            const int legX = isLeft ? 310 - 60 * legsLeft++ : 570 + 60 * legsRight++;
            const std::string legName = "P_satOuter_" + leg;
            schematic << emit_p_sat(legName, "A_" + leg, "l_" + leg, "mu_r", "B_sat", {legX, yBase + 50}, "up", false);
            schematic << emit_connection("Magnetic", columnEnd, columnEndTerminal, legName, 1,
                                         {{magX, topNodeY}, {legX, topNodeY}});
            std::string previous = legName;
            int gapPosition = 0;
            auto legGaps = core.find_gaps_by_column(columns[ci]);
            for (size_t gi = 0; gi < legGaps.size(); ++gi) {
                if (legGaps[gi].get_length() <= 0) continue;
                const std::string gapId = "gap_c" + std::to_string(ci) + "_g" + std::to_string(gi);
                schematic << emit_p_air("P_air_" + gapId, "A_" + gapId, "l_" + gapId,
                                        {legX, yBase + 100 + 40 * gapPosition++}, "up", false);
                schematic << emit_connection("Magnetic", previous, 2, "P_air_" + gapId, 1);
                previous = "P_air_" + gapId;
            }
            schematic << emit_connection("Magnetic", "P_satCenter", 2, previous, 2,
                                         {{magX, bottomNodeY}, {legX, bottomNodeY}});
        }
    }
}

void CircuitSimulatorExporterPlecsModel::build_electrical_schematic(
    std::ostringstream& schematic,
    const std::vector<Winding>& windings,
    bool isMultiColumn, int yBase) {

    const int magX = 440;
    const int vSrcX = 205;
    const int loadX = 635;
    const int scopeX = 720;
    const int probeX = 660;
    const int ySpacing = 60;
    size_t numWindings = windings.size();

    schematic << emit_ac_voltage_source("V_ac", {vSrcX, yBase});

    // Load resistor per secondary winding
    int secCount = 0;
    for (size_t i = 0; i < numWindings; ++i) {
        if (windings[i].get_isolation_side() == IsolationSide::PRIMARY) continue;
        std::string rName = (secCount == 0) ? "R_load" : "R_load_" + std::to_string(secCount);
        int secY = yBase - static_cast<int>(i) * ySpacing + 30;
        schematic << emit_resistor(rName, "RL", {loadX, secY});
        secCount++;
    }

    // Scope + Probe
    int scopeY = isMultiColumn ? yBase - 160 : yBase - 120;
    schematic << emit_scope("Scope", {scopeX, scopeY});
    std::vector<std::pair<std::string, std::string>> probeSignals = {{"V_ac", "Source voltage"}};
    secCount = 0;
    for (size_t i = 0; i < numWindings; ++i) {
        if (windings[i].get_isolation_side() == IsolationSide::PRIMARY) continue;
        std::string rName = (secCount == 0) ? "R_load" : "R_load_" + std::to_string(secCount);
        probeSignals.push_back({rName, "Resistor voltage " + std::to_string(secCount)});
        secCount++;
    }
    schematic << emit_probe("Probe", {probeX, scopeY}, probeSignals);

    // Wire connections
    secCount = 0;
    for (size_t i = 0; i < numWindings; ++i) {
        std::string miName = "MagInt_w" + std::to_string(i);
        if (windings[i].get_isolation_side() == IsolationSide::PRIMARY) {
            schematic << emit_connection("Wire", miName, 1, "V_ac", 1,
                                         {{magX - 75, yBase - 15}, {vSrcX, yBase - 15}});
            schematic << emit_connection("Wire", miName, 2, "V_ac", 2,
                                         {{magX - 75, yBase + 15}, {vSrcX, yBase + 15}});
        } else {
            std::string rName = (secCount == 0) ? "R_load" : "R_load_" + std::to_string(secCount);
            int secY = yBase - static_cast<int>(i) * ySpacing;
            schematic << emit_connection("Wire", miName, 1, rName, 1,
                                         {{magX + 65, secY - 15}, {loadX, secY - 15}});
            schematic << emit_connection("Wire", miName, 2, rName, 2,
                                         {{magX + 65, secY + 15}, {loadX, secY + 15}});
            secCount++;
        }
    }

    schematic << emit_connection("Signal", "Probe", 1, "Scope", 1);
}

std::string CircuitSimulatorExporterPlecsModel::assemble_plecs_file(
    const std::string& name, const std::string& initStr, const std::string& schematicStr) {
    std::string result;
    result += emit_header(name);
    result += encode_init_commands(initStr);
    result += emit_footer();
    result += schematicStr;
    return result;
}

std::string CircuitSimulatorExporterPlecsModel::export_magnetic_as_subcircuit(
    Magnetic magnetic, double frequency, double temperature,
    [[maybe_unused]] std::optional<std::string> filePathOrFile,
    [[maybe_unused]] CircuitSimulatorExporterCurveFittingModes mode,
    [[maybe_unused]] std::optional<CoreLossReferenceFlux> coreLossReference) {

    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    auto columns = core.get_columns();
    auto windings = coil.get_functional_description();
    bool isMultiColumn = columns.size() > 1;

    std::string name = require_plecs_quoted_text(magnetic.get_reference(), "magnetic reference");
    if (name.empty()) name = "magnetic";

    // Build InitializationCommands
    std::ostringstream init;
    init << std::scientific << std::setprecision(_precision);
    init << "%% PLECS model generated by OpenMagnetics\n";
    init << "%% Component: " << name << "\n\n";
    init << "%% Simulation\n";
    init << "tsim = 0.01;\n\n";
    init << "%% Electrical\n";
    init << "V_p = 1;\n";
    init << "f_sin = " << frequency << ";\n";
    init << "RL = 1e3;\n\n";

    build_physical_init(init, core, windings, columns, temperature);

    // DC resistance per winding
    for (size_t i = 0; i < windings.size(); ++i) {
        double dcR = WindingLosses::calculate_effective_resistance_of_winding(magnetic, i, 0.1, temperature);
        init << "R_dc_w" << i << " = " << dcR << ";\n";
    }

    // Build schematic
    std::ostringstream schematic;
    schematic << emit_schematic_header();

    int yBase = isMultiColumn ? 390 : 290;
    build_magnetic_schematic(init, schematic, core, windings, columns, isMultiColumn, yBase);
    build_electrical_schematic(schematic, windings, isMultiColumn, yBase);

    schematic << emit_schematic_footer();

    return assemble_plecs_file(name, init.str(), schematic.str());
}

std::string CircuitSimulatorExporterPlecsModel::export_magnetic_as_symbol(
    Magnetic magnetic, [[maybe_unused]] std::optional<std::string> filePathOrFile) {

    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    auto columns = core.get_columns();
    auto windings = coil.get_functional_description();
    bool isMultiColumn = columns.size() > 1;

    std::string name = require_plecs_quoted_text(magnetic.get_reference(), "magnetic reference");
    if (name.empty()) name = "magnetic";

    // Build InitializationCommands (no simulation/electrical params)
    std::ostringstream init;
    init << std::scientific << std::setprecision(_precision);
    init << "%% PLECS subcircuit symbol generated by OpenMagnetics\n";
    init << "%% Component: " << name << "\n\n";

    build_physical_init(init, core, windings, columns, defaults.ambientTemperature);

    // Build schematic — magnetic circuit only
    std::ostringstream schematic;
    schematic << emit_schematic_header();

    int yBase = isMultiColumn ? 390 : 290;
    build_magnetic_schematic(init, schematic, core, windings, columns, isMultiColumn, yBase);

    schematic << emit_schematic_footer();

    return assemble_plecs_file(name, init.str(), schematic.str());
}

} // namespace OpenMagnetics
