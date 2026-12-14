#pragma once
#include "constructive_models/MasMigration.h"
#include <MAS.hpp>
#include "processors/Inputs.h"
#include "constructive_models/Wire.h"
#include "constructive_models/InsulationMaterial.h"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <cmrc/cmrc.hpp>

CMRC_DECLARE(insulationData);
using namespace MAS;

namespace OpenMagnetics {


class CoilSectionInterface {
    public:
    enum class LayerPurpose : int { MECHANICAL, INSULATING };
    CoilSectionInterface() = default;
    virtual ~CoilSectionInterface() = default;

    private:
    double totalMarginTapeDistance = 0;
    double solidInsulationThickness = 0;
    size_t numberLayersInsulation = 0;
    LayerPurpose layerPurpose;
    std::optional<size_t> barrierDividerIndex;

    public:

    // ABT #1175: set when this interface is not a tape but a bobbin DIVIDER - the two windings sit
    // in different chambers of a split former and the wall between them is the barrier. Then the
    // interface carries no insulation layers and no margin tape, and this names the divider (its
    // index in the bobbin's processedDescription.dividers) that provides the separation.
    std::optional<size_t> get_barrier_divider_index() const { return barrierDividerIndex; }
    void set_barrier_divider_index(std::optional<size_t> value) { this->barrierDividerIndex = value; }

    double get_total_margin_tape_distance() const { return totalMarginTapeDistance; }
    void set_total_margin_tape_distance(const double & value) { this->totalMarginTapeDistance = value; }

    double get_solid_insulation_thickness() const { return solidInsulationThickness; }
    void set_solid_insulation_thickness(const double & value) { this->solidInsulationThickness = value; }

    size_t get_number_layers_insulation() const { return numberLayersInsulation; }
    void set_number_layers_insulation(const size_t & value) { this->numberLayersInsulation = value; }

    LayerPurpose get_layer_purpose() const { return layerPurpose; }
    void set_layer_purpose(LayerPurpose value) { this->layerPurpose = value; }
};

// ABT #1174 (WP5, MAS-RFC 0016): one terminated winding end, as insulation coordination sees it.
// Reported by Coil::calculate_insulation_coordination_result(); an MKF struct, never MAS output
// (the RFC's leadCreepage schema field was withdrawn on 2026-09-13).
class LeadInsulation {
    public:
    std::string winding;
    End end = End::START;
    // True when the lead leaves a margin-wound winding window: it runs across the margin band (and
    // out through the flange) on its way to the terminal, so its own insulation is what stands
    // between the winding and the other side of that margin.
    bool crossesMargin = false;
    bool sleeved = false;
    // The creepage the construction keeps along this lead where it crosses the margin: the margin
    // width when the lead is sleeved or its wire's own insulation covers the requirement, 0 when a
    // bare/enamelled lead bridges the margin. Empty when the lead crosses no margin (there is no
    // margin-borne creepage path to report).
    std::optional<double> creepageDistance;
    // The creepage distance the standards require (InsulationCoordinator::calculate_creepage_distance
    // with clearance included), the figure the margin was sized to.
    double requiredCreepageDistance = 0;
    std::optional<ConnectionSleeve> sleeve;
};

// ABT #1174: MKF's insulation-coordination result. The MAS InsulationCoordination figures (clearance,
// creepage, withstand voltage, distance through insulation) plus one LeadInsulation per terminated
// winding end.
class InsulationCoordinationResult : public InsulationCoordination {
    private:
    std::vector<LeadInsulation> leads;
    public:
    const std::vector<LeadInsulation>& get_leads() const { return leads; }
    void set_leads(const std::vector<LeadInsulation>& value) { leads = value; }
};

class InsulationStandard {
  private:
  protected:
  public:
    virtual double calculate_withstand_voltage(Inputs& inputs) = 0;
    virtual double calculate_clearance(Inputs& inputs) = 0;
    virtual double calculate_creepage_distance(Inputs& inputs, bool includeClearance = false) = 0;

    // ABT #1269: THE VOLTAGE THE BARRIER ACTUALLY SEPARATES, for every standard.
    // Inputs::get_maximum_voltage_rms() is the largest WINDING excitation, which is the voltage
    // across a winding, not across the insulation being sized. In a mains-supplied part the
    // safeguard stands between the mains and the secondary, so the voltage across it is at least
    // the declared main supply voltage -- IEC 60335-1's model already sized on
    // max(mains, primary winding) while 62368-1, 60664-1 and 61558-1 sized on the winding alone,
    // and a 250 V mains flyback whose windings work at 123 V rms therefore read as an ES2 (harmless)
    // source and got NO distance through insulation where 62368-1 5.4.4.2 asks 0,4 mm for
    // reinforced. One rule, used by every standard's distance-through-insulation.
    // Defined inline so every consumer (and the tests that pin this rule) sees one definition; at
    // -O3 the out-of-line copy was inlined away and nothing outside this library could link to it.
    static double working_voltage_across_barrier(Inputs& inputs) {
        double workingVoltage = inputs.get_maximum_voltage_rms();
        if (inputs.get_design_requirements().get_insulation() &&
            inputs.get_design_requirements().get_insulation()->get_main_supply_voltage()) {
            workingVoltage = std::max(workingVoltage, resolve_dimensional_values(inputs.get_main_supply_voltage()));
        }
        return workingVoltage;
    }

    InsulationStandard() = default;
    virtual ~InsulationStandard() = default;
    double iec60664Part1MaximumFrequency = 30000;
    double lowerAltitudeLimit = 2000;


    // static std::shared_ptr<InsulationStandard> factory(Standard standard);
};

class InsulationIEC60664Model : public InsulationStandard {
  public:
    double calculate_distance_through_insulation(Inputs& inputs);
    double calculate_withstand_voltage(Inputs& inputs);
    double calculate_clearance(Inputs& inputs);
    double calculate_creepage_distance(Inputs& inputs, bool includeClearance = false);
    double get_rated_impulse_withstand_voltage(OvervoltageCategory overvoltageCategory, double ratedVoltage, IsolationClass insulationType);
    double get_rated_insulation_voltage(double mainSupplyVoltage);
    double get_creepage_distance(PollutionDegree pollutionDegree, Cti cti, double voltageRms, WiringTechnology wiringType = WiringTechnology::WOUND);
    double get_creepage_distance_over_30kHz(double voltageRms, double frequency);
    std::optional<double> get_creepage_distance_planar(PollutionDegree pollutionDegree, Cti cti, double voltageRms);

    double get_clearance_table_f2(PollutionDegree pollutionDegree, double ratedImpulseWithstandVoltage);
    double get_clearance_table_f8(double ratedImpulseWithstandVoltage);
    std::optional<double> get_clearance_planar(double altitude, double ratedImpulseWithstandVoltage);
    double get_clearance_altitude_factor_correction(double frequency);
    double get_clearance_over_30kHz(double voltageRms, double frequency, double currentClearance);
    double calculate_distance_through_insulation_over_30kHz(double workingVoltage);
    bool electric_field_strength_is_valid(double dti, double voltage);

    double iec60664Part1MaximumFrequency = 30000;
    std::vector<std::pair<double, double>> part1TableA2;
    std::map<std::string, std::vector<std::pair<double, double>>> part1TableF1;
    std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>> part1TableF2;
    std::vector<std::pair<double, double>> part1TableF3;
    std::map<std::string, std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>>> part1TableF5;
    std::map<std::string, std::vector<std::pair<double, double>>> part1TableF8;
    std::vector<std::pair<double, double>> part4Table1;
    std::map<double, std::vector<std::pair<double, double>>> part4Table2;
    std::map<std::string, std::vector<std::pair<double, double>>> part5Table2;
    std::map<std::string, std::vector<std::pair<double, double>>> part5Table3;
    std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>> part5Table4;

    InsulationIEC60664Model() {
        auto fs = cmrc::insulationData::get_filesystem();
        {
            auto data = fs.open("src/data/insulation_standards/IEC_60664-1.json");
            json jf = json::parse(std::string(data.begin(), data.end()));
            OpenMagnetics::compat::migrate_pre_1_0(jf);
            part1TableA2 = jf["A.2"];
            part1TableF1 = jf["F.1"];
            part1TableF2 = jf["F.2"];
            part1TableF3 = jf["F.3"];
            part1TableF5 = jf["F.5"];
            part1TableF8 = jf["F.8"];
        }
        {
            auto data = fs.open("src/data/insulation_standards/IEC_60664-4.json");
            json jf = json::parse(std::string(data.begin(), data.end()));
            OpenMagnetics::compat::migrate_pre_1_0(jf);
            part4Table1 = jf["Table 1"];

            std::map<std::string, std::vector<std::pair<double, double>>> temp;
            temp = jf["Table 2"];
            for (auto const& [standardFrequencyString, voltageList] : temp)
            {
                double standardFrequency = std::stod(standardFrequencyString);
                part4Table2[standardFrequency] = voltageList;
            }
        }
        {
            auto data = fs.open("src/data/insulation_standards/IEC_60664-5.json");
            json jf = json::parse(std::string(data.begin(), data.end()));
            OpenMagnetics::compat::migrate_pre_1_0(jf);
            part5Table2 = jf["Table 2"];
            part5Table3 = jf["Table 3"];
            part5Table4 = jf["Table 4"];
        }
    }

    InsulationIEC60664Model(json data) {
        part1TableA2 = data["IEC_60664-1"]["A.2"];
        part1TableF1 = data["IEC_60664-1"]["F.1"];
        part1TableF2 = data["IEC_60664-1"]["F.2"];
        part1TableF3 = data["IEC_60664-1"]["F.3"];
        part1TableF5 = data["IEC_60664-1"]["F.5"];
        part1TableF8 = data["IEC_60664-1"]["F.8"];

        part4Table1 = data["IEC_60664-4"]["Table 1"];
        std::map<std::string, std::vector<std::pair<double, double>>> temp;
        temp = data["IEC_60664-4"]["Table 2"];
        for (auto const& [standardFrequencyString, voltageList] : temp)
        {
            double standardFrequency = std::stod(standardFrequencyString);
            part4Table2[standardFrequency] = voltageList;
        }

        part5Table2 = data["IEC_60664-5"]["Table 2"];
        part5Table3 = data["IEC_60664-5"]["Table 3"];
        part5Table4 = data["IEC_60664-5"]["Table 4"];
    }
};

class InsulationIEC62368Model : public InsulationStandard {
  public:
    // Each throws when the design has no insulation requirement or names no standard (ABT #1228).
    static void require_insulation_requirement(Inputs& inputs, const std::string& quantity);
    double calculate_withstand_voltage(Inputs& inputs);
    double calculate_clearance(Inputs& inputs);
    double calculate_creepage_distance(Inputs& inputs, bool includeClearance = false);
    double calculate_distance_through_insulation(Inputs& inputs);

    double get_es2_voltage_limit(double frequency);
    double get_working_voltage(Inputs& inputs);
    double get_working_voltage_rms(Inputs& inputs);
    double get_required_withstand_voltage(Inputs& inputs);
    double get_voltage_due_to_transient_overvoltages(double requiredWithstandVoltage, IsolationClass insulationType);
    double get_voltage_due_to_recurring_peak_voltages(double workingVoltage, IsolationClass insulationType);
    double get_voltage_due_to_temporary_overvoltages(double supplyVoltageRms, IsolationClass insulationType);
    double get_reduction_factor_per_material(std::string material, double frequency);
    double get_clearance_table_10(double supplyVoltagePeak, IsolationClass insulationType, PollutionDegree pollutionDegree);
    double get_clearance_table_11(double supplyVoltagePeak, IsolationClass insulationType, PollutionDegree pollutionDegree);
    double get_clearance_table_14(double supplyVoltagePeak, IsolationClass insulationType, PollutionDegree pollutionDegree);
    double get_altitude_factor(double altitude);
    double get_creepage_distance_table_17(double voltageRms, IsolationClass insulationType, PollutionDegree pollutionDegree, Cti cti);
    double get_creepage_distance_table_18(double voltageRms, double frequency, PollutionDegree pollutionDegree, IsolationClass insulationType);
    double get_voltage_due_to_temporary_overvoltages_procedure_1(double supplyVoltagePeak);
    double get_mains_transient_voltage(double supplyVoltagePeak, OvervoltageCategory overvoltageCategory);
    double get_distance_table_G13(double workingVoltage, IsolationClass insulationType);

    double iec62368LowerFrequency = 30000;
    std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>> table10;
    std::map<std::string, std::vector<std::pair<double, double>>> table11;
    std::map<std::string, std::vector<std::pair<double, double>>> table12;
    std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>> table14;
    std::vector<std::pair<double, double>> table15;
    std::vector<std::pair<double, double>> table16;
    std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>> table17;
    std::map<double, std::vector<std::pair<double, double>>> table18;
    std::map<std::string, std::vector<std::pair<double, double>>> table21;
    std::map<std::string, std::vector<std::pair<double, double>>> table22;
    std::map<std::string, std::vector<std::pair<double, double>>> table25;
    std::map<std::string, std::vector<std::pair<double, double>>> table26;
    std::map<std::string, std::vector<std::pair<double, double>>> table27;
    std::map<std::string, std::vector<std::pair<double, double>>> tableG4;
    std::map<std::string, std::vector<std::pair<double, double>>> tableG13;

    InsulationIEC62368Model() {
        auto fs = cmrc::insulationData::get_filesystem();
        {
            auto data = fs.open("src/data/insulation_standards/IEC_62368-1.json");
            json jf = json::parse(std::string(data.begin(), data.end()));
            OpenMagnetics::compat::migrate_pre_1_0(jf);
            table10 = jf["Table 10"];
            table11 = jf["Table 11"];
            table12 = jf["Table 12"];
            table14 = jf["Table 14"];
            table15 = jf["Table 15"];
            table16 = jf["Table 16"];
            table17 = jf["Table 17"];

            std::map<std::string, std::vector<std::pair<double, double>>> temp;
            temp = jf["Table 18"];
            for (auto const& [standardFrequencyString, voltageList] : temp)
            {
                double standardFrequency = std::stod(standardFrequencyString);
                table18[standardFrequency] = voltageList;
            }

            table21 = jf["Table 21"];
            table22 = jf["Table 22"];
            table25 = jf["Table 25"];
            table26 = jf["Table 26"];
            table27 = jf["Table 27"];
            tableG4 = jf["Table G.4"];
            tableG13 = jf["Table G.13"];
        }
    }

    InsulationIEC62368Model(json data) {
        table10 = data["IEC_62368-1"]["Table 10"];
        table11 = data["IEC_62368-1"]["Table 11"];
        table12 = data["IEC_62368-1"]["Table 12"];
        table14 = data["IEC_62368-1"]["Table 14"];
        table15 = data["IEC_62368-1"]["Table 15"];
        table16 = data["IEC_62368-1"]["Table 16"];
        table17 = data["IEC_62368-1"]["Table 17"];

        std::map<std::string, std::vector<std::pair<double, double>>> temp;
        temp = data["IEC_62368-1"]["Table 18"];
        for (auto const& [standardFrequencyString, voltageList] : temp)
        {
            double standardFrequency = std::stod(standardFrequencyString);
            table18[standardFrequency] = voltageList;
        }

        table21 = data["IEC_62368-1"]["Table 21"];
        table22 = data["IEC_62368-1"]["Table 22"];
        table25 = data["IEC_62368-1"]["Table 25"];
        table26 = data["IEC_62368-1"]["Table 26"];
        table27 = data["IEC_62368-1"]["Table 27"];
        tableG4 = data["IEC_62368-1"]["Table G.4"];
        tableG13 = data["IEC_62368-1"]["Table G.13"];
    }
};

class InsulationIEC61558Model : public InsulationStandard {
  private:
    json _data;
  public:
    double calculate_distance_through_insulation(Inputs& inputs, bool usingThinLayers = true);
    double calculate_withstand_voltage(Inputs& inputs);
    double calculate_clearance(Inputs& inputs);
    double calculate_creepage_distance(Inputs& inputs, bool includeClearance = false);
    double get_withstand_voltage_table_14(OvervoltageCategory overvoltageCategory, IsolationClass insulationType, double workingVoltage);
    double get_clearance_table_20(OvervoltageCategory overvoltageCategory, PollutionDegree pollutionDegree, IsolationClass insulationType, double workingVoltage);
    double get_creepage_distance_table_21(Cti cti, PollutionDegree pollutionDegree, IsolationClass insulationType, double workingVoltage);
    double get_distance_through_insulation_table_22(IsolationClass insulationType, double workingVoltage, bool usingThinLayers = true);
    double get_working_voltage_rms(Inputs& inputs);
    double get_working_voltage_peak(Inputs& inputs);
    double calculate_distance_through_insulation_over_30kHz(double workingVoltage);
    double calculate_clearance_over_30kHz(IsolationClass insulationType, double workingVoltage);
    double calculate_creepage_distance_over_30kHz(IsolationClass insulationType, PollutionDegree pollutionDegree, double frequency, double workingVoltage);
    bool electric_field_strength_is_valid(double dti, double voltage);

    double iec61558MinimumWorkingVoltage = 25;
    double iec61558MaximumSupplyVoltage = 1100;
    double iec61558MaximumStandardFrequency = 30000;
    std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>> table14;
    std::map<std::string, std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>>> table20;
    std::map<std::string, std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>>> table21;
    std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>> table22;
    std::map<std::string, std::vector<std::pair<double, double>>> table23;
    std::map<std::string, std::vector<std::pair<double, double>>> table102;
    std::map<std::string, std::vector<std::pair<double, double>>> table103;
    std::map<std::string, std::vector<std::pair<double, double>>> table104;
    std::map<double, std::vector<std::pair<double, double>>> table105;
    std::map<double, std::vector<std::pair<double, double>>> table106;
    std::map<double, std::vector<std::pair<double, double>>> table107;
    std::map<double, std::vector<std::pair<double, double>>> table108;
    std::map<double, std::vector<std::pair<double, double>>> table109;
    std::map<double, std::vector<std::pair<double, double>>> table110;


    InsulationIEC61558Model() {
        auto fs = cmrc::insulationData::get_filesystem();
        {
            auto data = fs.open("src/data/insulation_standards/IEC_61558-1.json");
            json jf = json::parse(std::string(data.begin(), data.end()));
            OpenMagnetics::compat::migrate_pre_1_0(jf);
            table14 = jf["Table 14"];
            table20 = jf["Table 20"];
            table21 = jf["Table 21"];
            table22 = jf["Table 22"];
            table23 = jf["Table 23"];
        }
        {
            auto data = fs.open("src/data/insulation_standards/IEC_61558-2-16.json");
            json jf = json::parse(std::string(data.begin(), data.end()));
            OpenMagnetics::compat::migrate_pre_1_0(jf);
            table102 = jf["Table 102"];
            table103 = jf["Table 103"];
            table104 = jf["Table 104"];


            std::map<std::string, std::vector<std::pair<double, double>>> temp;
            temp = jf["Table 105"];
            for (auto const& [standardFrequencyString, voltageList] : temp)
            {
                double standardFrequency = std::stod(standardFrequencyString);
                table105[standardFrequency] = voltageList;
            }
            temp = jf["Table 106"];
            for (auto const& [standardFrequencyString, voltageList] : temp)
            {
                double standardFrequency = std::stod(standardFrequencyString);
                table106[standardFrequency] = voltageList;
            }
            temp = jf["Table 107"];
            for (auto const& [standardFrequencyString, voltageList] : temp)
            {
                double standardFrequency = std::stod(standardFrequencyString);
                table107[standardFrequency] = voltageList;
            }
            temp = jf["Table 108"];
            for (auto const& [standardFrequencyString, voltageList] : temp)
            {
                double standardFrequency = std::stod(standardFrequencyString);
                table108[standardFrequency] = voltageList;
            }
            temp = jf["Table 109"];
            for (auto const& [standardFrequencyString, voltageList] : temp)
            {
                double standardFrequency = std::stod(standardFrequencyString);
                table109[standardFrequency] = voltageList;
            }
            temp = jf["Table 110"];
            for (auto const& [standardFrequencyString, voltageList] : temp)
            {
                double standardFrequency = std::stod(standardFrequencyString);
                table110[standardFrequency] = voltageList;
            }
        }
    }

    InsulationIEC61558Model(json data) {
        _data = data;
        table14 = data["IEC_61558-1"]["Table 14"];
        table20 = data["IEC_61558-1"]["Table 20"];
        table21 = data["IEC_61558-1"]["Table 21"];
        table22 = data["IEC_61558-1"]["Table 22"];
        table23 = data["IEC_61558-1"]["Table 23"];
        table102 = data["IEC_61558-2-16"]["Table 102"];
        table103 = data["IEC_61558-2-16"]["Table 103"];
        table104 = data["IEC_61558-2-16"]["Table 104"];
        std::map<std::string, std::vector<std::pair<double, double>>> temp;
        temp = data["IEC_61558-2-16"]["Table 105"];
        for (auto const& [standardFrequencyString, voltageList] : temp)
        {
            double standardFrequency = std::stod(standardFrequencyString);
            table105[standardFrequency] = voltageList;
        }
        temp = data["IEC_61558-2-16"]["Table 106"];
        for (auto const& [standardFrequencyString, voltageList] : temp)
        {
            double standardFrequency = std::stod(standardFrequencyString);
            table106[standardFrequency] = voltageList;
        }
        temp = data["IEC_61558-2-16"]["Table 107"];
        for (auto const& [standardFrequencyString, voltageList] : temp)
        {
            double standardFrequency = std::stod(standardFrequencyString);
            table107[standardFrequency] = voltageList;
        }
        temp = data["IEC_61558-2-16"]["Table 108"];
        for (auto const& [standardFrequencyString, voltageList] : temp)
        {
            double standardFrequency = std::stod(standardFrequencyString);
            table108[standardFrequency] = voltageList;
        }
        temp = data["IEC_61558-2-16"]["Table 109"];
        for (auto const& [standardFrequencyString, voltageList] : temp)
        {
            double standardFrequency = std::stod(standardFrequencyString);
            table109[standardFrequency] = voltageList;
        }
        temp = data["IEC_61558-2-16"]["Table 110"];
        for (auto const& [standardFrequencyString, voltageList] : temp)
        {
            double standardFrequency = std::stod(standardFrequencyString);
            table110[standardFrequency] = voltageList;
        }
    }
};

class InsulationIEC60335Model : public InsulationStandard {
  private:
    json _data;
  public:
    double calculate_distance_through_insulation(Inputs& inputs);
    double calculate_withstand_voltage(Inputs& inputs);
    double calculate_clearance(Inputs& inputs);
    double calculate_creepage_distance(Inputs& inputs, bool includeClearance = false);
    double get_rated_impulse_withstand_voltage(OvervoltageCategory overvoltageCategory, double ratedVoltage);
    double get_clearance_table_16(PollutionDegree pollutionDegree, std::optional<WiringTechnology> wiringType, IsolationClass insulationType, double ratedImpulseWithstandVoltage);
    double get_distance_through_insulation_table_19(OvervoltageCategory overvoltageCategory, double ratedVoltage);
    double get_withstand_voltage_table_7(IsolationClass insulationType, double ratedVoltage);
    double get_withstand_voltage_formula_table_7(IsolationClass insulationType, double workingVoltage);
    double get_creepage_distance_table_17(Cti cti, PollutionDegree pollutionDegree, double workingVoltage);
    double get_creepage_distance_table_18(Cti cti, PollutionDegree pollutionDegree, double workingVoltage);

    double ieC60335MaximumStandardFrequency = 30000;
    std::map<std::string, std::vector<std::pair<double, double>>> table7;
    std::map<std::string, std::vector<std::pair<double, double>>> table15;
    std::vector<std::pair<double, double>> table16;
    std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>> table17;
    std::map<std::string, std::map<std::string, std::vector<std::pair<double, double>>>> table18;
    std::map<std::string, std::vector<std::pair<double, double>>> table19;


    InsulationIEC60335Model() {
        auto fs = cmrc::insulationData::get_filesystem();
        {
            auto data = fs.open("src/data/insulation_standards/IEC_60335-1.json");
            json jf = json::parse(std::string(data.begin(), data.end()));
            OpenMagnetics::compat::migrate_pre_1_0(jf);
            table7 = jf["Table 7"];
            table15 = jf["Table 15"];
            table16 = jf["Table 16"];
            table17 = jf["Table 17"];
            table18 = jf["Table 18"];
            table19 = jf["Table 19"];
        }
    }

    InsulationIEC60335Model(json data) {
        _data = data;
        table7 = data["IEC_60335-1"]["Table 7"];
        table15 = data["IEC_60335-1"]["Table 15"];
        table16 = data["IEC_60335-1"]["Table 16"];
        table17 = data["IEC_60335-1"]["Table 17"];
        table18 = data["IEC_60335-1"]["Table 18"];
        table19 = data["IEC_60335-1"]["Table 19"];
    }
};

class InsulationCoordinator {
  private:
  protected:
    std::shared_ptr<InsulationIEC60664Model> _insulationIEC60664Model;
    std::shared_ptr<InsulationIEC62368Model> _insulationIEC62368Model;
    std::shared_ptr<InsulationIEC61558Model> _insulationIEC61558Model;
    std::shared_ptr<InsulationIEC60335Model> _insulationIEC60335Model;

  public:
    // Each throws when the design has no insulation requirement or names no standard (ABT #1228).
    static void require_insulation_requirement(Inputs& inputs, const std::string& quantity);
    double calculate_withstand_voltage(Inputs& inputs);
    double calculate_clearance(Inputs& inputs);
    double calculate_creepage_distance(Inputs& inputs, bool includeClearance = false);
    double calculate_distance_through_insulation(Inputs& inputs);
    InsulationCoordination calculate_insulation_coordination(Inputs& inputs);
    std::optional<CoilSectionInterface> calculate_coil_section_interface_layers(Inputs& inputs, Wire leftWire, Wire rightWire, InsulationMaterial insulationMaterial);
    static bool can_fully_insulated_wire_be_used(Inputs& inputs);

    // ABT #1174 (WP5, MAS-RFC 0016): the sleeve a terminal lead of `wire` needs, or nullopt when it
    // needs none. A sleeve is needed iff (a) the design has a SAFETY insulation requirement (basic,
    // supplementary, double or reinforced; functional insulation is not a safety boundary), (b) the
    // lead crosses a margin (Power Integrations AN-18: "Insulating tubing ... is used to cover all
    // start and finish leads of a margin wound transformer"), and (c) the wire's own insulation does
    // not already provide the layers that let the coil drop its margin
    // (times_withstand_voltage_is_covered_by_wires: 2 for functional/basic/supplementary, 3 for
    // double/reinforced) -- and under IEC 60335-1 / IEC 60664-1, which do not accept a fully
    // insulated wire as that insulation (can_fully_insulated_wire_be_used), the wire never counts.
    // The sleeve withstands the same voltage as the section interfaces. Its wall is the thinnest one
    // on offer in insulationMaterialDatabase among materials with form == sleeve, rated at or above
    // lead_sleeve_required_temperature, that is >= the distance through insulation the standards
    // require (ABT #1269: their own number, see below) and whose dielectric strength at that wall
    // withstands the voltage; a tie on wall goes to the lowest temperature class that satisfies.
    // Throws when no material does, naming the requirement.
    std::optional<ConnectionSleeve> calculate_lead_sleeve_requirements(Inputs& inputs, Wire wire, bool crossesMargin);
    // The temperature a lead sleeve must be rated for, in Celsius: the highest of the design's
    // required operating temperature (maximum), the operating points' ambient temperatures and the
    // lead wire coating's own temperature rating, whichever are present. Throws when none is.
    static double lead_sleeve_required_temperature(Inputs& inputs, Wire& wire);
    // IEC 60085 thermal class to its maximum continuous temperature in Celsius (Y 90, A 105, E 120,
    // B 130, F 155, H 180, N/200 200, R/220 220, 250 250); a numeric class is already Celsius.
    static double temperature_class_to_celsius(const TemperatureClassUnion& temperatureClass);
    // ABT #3528: the highest temperature any insulation MKF knows is rated for, in Celsius: the highest of every
    // IEC 60085 thermal class (temperature_class_to_celsius of each TemperatureClassEnum value) and of the thermal
    // class of every material in insulationMaterialDatabase (loaded when empty). No winding insulation survives
    // continuously above it, so a winding solved hotter than this is at no temperature a real winding can run at.
    // Derived from the data on every call (the database can change); throws when neither gives a class.
    static double get_highest_insulation_temperature_class();
    // The diameter a sleeve has to slide over: a round or litz wire's outer diameter, the diagonal of
    // a rectangular, foil or planar conductor's outer envelope.
    static double lead_outer_diameter(Wire& wire);

    // THE WALL IS THE STANDARDS' OWN NUMBER (ABT #1269). AN-18's "minimum wall thickness of 0.4 mm"
    // is stated "to meet thickness requirements for REINFORCED insulation", and that is exactly what
    // the distance-through-insulation models already return: IEC 62368-1 5.4.4.6 requires 0.4 mm for
    // supplementary and reinforced single-layer solid insulation above the ES2 limit and NOTHING for
    // basic (thin-sheet multilayer exempt); IEC 60950-1 had the same rule. A flat 0.4 mm floor on top
    // of them therefore added nothing where the standard applies and INVENTED a requirement where it
    // does not, forcing a thicker sleeve (and a deeper reserved row) onto basic-insulation leads. The
    // withstand check below is what guards a thin pick.
    // Practice value, stated in every emitted sleeve: the sleeve's inner diameter is the lead's outer
    // diameter plus 0.1 mm of slide clearance.
    static constexpr double leadSleeveInnerDiameterClearance = 0.1e-3;
    // THE EXTENT IS AN END CONDITION (ABT #1269). WHERE the sleeve must reach is creepage: it covers
    // the bare enamelled lead across the whole margin band and ends at or past the margin's inner
    // face (Coil publishes that crossing per route as ConnectionRoute::marginInnerFace), which is
    // AN-18's "from the transformer pin to inside of the margin barrier". HOW FAR PAST is mechanical:
    // the winding lying over the end is what stops it retracting. The overlap returned here is the
    // turn pitch the end has to be captured under: captureTurnsIntoWinding x the lead's own outer
    // diameter. Mechanical retention, so it scales with the wire; no fixed length is used, because
    // no standard states one (the clauses govern what the sleeve is, not how far it reaches).
    static double lead_sleeve_overlap_into_winding(Wire& wire);
    // One solid sleeve layer: the wall above already carries the reinforced-insulation thickness.
    static constexpr int64_t leadSleeveNumberLayers = 1;
    static std::vector<std::vector<WireSolidInsulationRequirements>> get_solid_insulation_requirements_for_wires(Inputs& inputs, std::vector<size_t> pattern, size_t repetitions);
    // Whether a winding combination still needs margin tape between adjacent windings, given
    // the solid insulation its wires are REQUIRED to carry and the insulation class the
    // requirements were generated for (a wire's requirement only means something against the
    // class it was built for: one basic-rated wire completes BASIC insulation, not DOUBLE).
    static bool needs_margin(std::vector<WireSolidInsulationRequirements> combinationSolidInsulationRequirementsForWires, std::vector<size_t> pattern, size_t repetitions, IsolationClass insulationClass);
    // The class needs_margin must judge a combination of these inputs against: FUNCTIONAL when
    // the design has no insulation requirement.
    static IsolationClass insulation_class_for_margin(Inputs& inputs);

    InsulationCoordinator() {
        // The standards' tables are fixed data read from the embedded resources, and nothing writes to a
        // model after construction, so they are parsed once per process (thread-safe static initialisation)
        // and shared. Every Coil holds a coordinator; parsing the four standards per coordinator was half of
        // the CPU time of a Henry design session (perf profile, 2026-10-01).
        static const auto iec60664 = std::make_shared<InsulationIEC60664Model>();
        static const auto iec62368 = std::make_shared<InsulationIEC62368Model>();
        static const auto iec61558 = std::make_shared<InsulationIEC61558Model>();
        static const auto iec60335 = std::make_shared<InsulationIEC60335Model>();
        _insulationIEC60664Model = iec60664;
        _insulationIEC62368Model = iec62368;
        _insulationIEC61558Model = iec61558;
        _insulationIEC60335Model = iec60335;
    }
    InsulationCoordinator(json data) {
        _insulationIEC60664Model = std::make_shared<InsulationIEC60664Model>(InsulationIEC60664Model(data));
        _insulationIEC62368Model = std::make_shared<InsulationIEC62368Model>(InsulationIEC62368Model(data));
        _insulationIEC61558Model = std::make_shared<InsulationIEC61558Model>(InsulationIEC61558Model(data));
        _insulationIEC60335Model = std::make_shared<InsulationIEC60335Model>(InsulationIEC60335Model(data));
    }

    virtual ~InsulationCoordinator() = default;
};

} // namespace OpenMagnetics