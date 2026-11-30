#include "processors/CircuitSimulatorInterface.h"
#include "processors/CircuitSimulatorExporterHelpers.h"
#include "physical_models/LeakageInductance.h"
#include "physical_models/ExtendedCantilever.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/WindingLosses.h"
#include "support/Settings.h"
#include "support/Utils.h"
#include "Defaults.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace OpenMagnetics {

// Forward declaration for free function defined in CircuitSimulatorInterface.cpp.
std::string to_string(double d, size_t precision);

// ============================================================================
// NL5 circuit simulator exporter
// ============================================================================

// ---- NL5 Component builder ----
struct Nl5Cmp {
    std::string type;      // e.g. "R_R", "L_L", "C_C", "W_W", "W_T2"
    int id;
    std::string name;
    int node0, node1;
    int node2 = -1, node3 = -1; // for 4-terminal (K, G)
    // Value parameter: for R=r, L=l, C=c, K=k
    std::string valParam;  // parameter name ("r","l","c","k")
    std::string valStr;    // value as string
    // Extra parameters
    std::map<std::string, std::string> extra;
    // Position
    int px = 0, py = 0, angle = 0;
    bool flip = false;
};

// ---- Engineering notation formatter for NL5 _txt attributes ----
static std::string nl5_to_eng(double v, int sigfigs = 4) {
    if (v == 0.0) return "0";
    bool neg = v < 0;
    double av = std::abs(v);
    std::string suffix; double scaled;
    if      (av >= 1e12) { scaled = av/1e12; suffix = "T"; }
    else if (av >= 1e9)  { scaled = av/1e9;  suffix = "G"; }
    else if (av >= 1e6)  { scaled = av/1e6;  suffix = "Meg"; }
    else if (av >= 1e3)  { scaled = av/1e3;  suffix = "k"; }
    else if (av >= 1.0)  { scaled = av;       suffix = ""; }
    else if (av >= 1e-3) { scaled = av*1e3;   suffix = "m"; }
    else if (av >= 1e-6) { scaled = av*1e6;   suffix = "u"; }
    else if (av >= 1e-9) { scaled = av*1e9;   suffix = "n"; }
    else if (av >= 1e-12){ scaled = av*1e12;  suffix = "p"; }
    else                 { scaled = av*1e15;  suffix = "f"; }
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", sigfigs, scaled);
    return (neg ? "-" : "") + std::string(buf) + suffix;
}

static std::string nl5_cmp_to_xml(const Nl5Cmp& cmp) {
    std::ostringstream ss;
    ss << "        <Cmp type=\"" << cmp.type << "\" id=\"" << cmp.id
       << "\" name=\"" << cmp.name << "\" descr=\"\" view=\"0\""
       << " node0=\"" << cmp.node0 << "\" node1=\"" << cmp.node1 << "\"";
    if (cmp.node2 >= 0) ss << " node2=\"" << cmp.node2 << "\"";
    if (cmp.node3 >= 0) ss << " node3=\"" << cmp.node3 << "\"";
    // model attribute: use explicit extra["model"] if present, otherwise derive from valParam
    if (cmp.extra.count("model")) {
        ss << " model=\"" << cmp.extra.at("model") << "\"";
    } else if (!cmp.valParam.empty()) {
        std::string mdl(1, static_cast<char>(std::toupper(static_cast<unsigned char>(cmp.valParam[0]))));
        ss << " model=\"" << mdl << "\"";
    }
    if (!cmp.valParam.empty()) {
        ss << " " << cmp.valParam << "=\"" << cmp.valStr << "\"";
        double dval = 0.0;
        try { dval = std::stod(cmp.valStr); } catch (...) {}
        ss << " " << cmp.valParam << "_txt=\"" << nl5_to_eng(dval) << "\"";
    }
    for (auto& [k, v] : cmp.extra) {
        if (k == "model") continue;  // already emitted above
        ss << " " << k << "=\"" << v << "\"";
    }
    ss << ">\n";
    ss << "          <Pos x=\"" << cmp.px << "\" y=\"" << cmp.py
       << "\" angle=\"" << cmp.angle << "\" flip=\"" << (cmp.flip ? "1" : "0") << "\" />\n";
    ss << "        </Cmp>\n";
    return ss.str();
}

static std::string nl5_label_to_xml(int id, const std::string& name, int node0, int px, int py) {
    std::ostringstream ss;
    ss << "        <Cmp type=\"label\" model=\"Label\" id=\"" << id
       << "\" name=\"" << name << "\" node0=\"" << node0 << "\">\n";
    ss << "          <Pos x=\"" << px << "\" y=\"" << py << "\" angle=\"0\" flip=\"0\" />\n";
    ss << "        </Cmp>\n";
    return ss.str();
}

// ============================================================================
// CircuitSimulatorExporterNl5Model::export_magnetic_as_subcircuit
// ============================================================================
// Uses NL5 Winding (W) components as documented in NL5 Reference:
// - Each winding is a W_Winding component with turns ratio
// - All winding "core" pins connect to a common core node
// - Magnetizing inductance connects from core node to ground
// - Leakage is modeled via series inductors
// - DC resistance and AC losses via series R/L/C networks
// ============================================================================
std::string CircuitSimulatorExporterNl5Model::export_magnetic_as_subcircuit(
    Magnetic magnetic,
    double frequency,
    double temperature,
    std::optional<std::string> filePathOrFile,
    CircuitSimulatorExporterCurveFittingModes mode,
    std::optional<CoreLossReferenceFlux> coreLossReference)
{
    auto coil = magnetic.get_coil();
    size_t numWindings = coil.get_functional_description().size();

    // Resolve mode
    auto resolvedMode = CircuitSimulatorExporter::resolve_curve_fitting_mode(mode);

    // Precompute ladder coefficients (if needed)
    std::vector<std::vector<double>> acCoeffs;

    if (resolvedMode != CircuitSimulatorExporterCurveFittingModes::ANALYTICAL) {
        acCoeffs = CircuitSimulatorExporter::calculate_ac_resistance_coefficients_per_winding(
            magnetic, temperature, CircuitSimulatorExporterCurveFittingModes::LADDER);
    }

    // ABT #2522 (Alf's decisions of 2026-11-25/26): the same core-loss model as the SPICE exporters
    // (CircuitSimulatorExporter::calculate_core_loss_model): the linear network in parallel with Lmag for the
    // material's loss data form, checked. NL5's behavioural core-loss element is not exported: NL5's syntax for a
    // current source driven by a branch voltage and its integral is not established from any available NL5 reference,
    // so the model says BehaviouralCoreLossStatus::UNSUPPORTED_BY_SIMULATOR and the netlist states it. It replaces the
    // historical SERIES fit of R_s, which this exporter placed in parallel with Lmag.
    auto coreLossTopology_nl5 = static_cast<CoreLossTopology>(Settings::GetInstance().get_circuit_simulator_core_loss_topology());
    auto coreLossModel = CircuitSimulatorExporter::calculate_core_loss_model(magnetic, frequency, temperature, coreLossTopology_nl5, coreLossReference,
                                                                             /*behaviouralSupported=*/false);
    const auto& coreNetwork = coreLossModel.network;
    const auto& coreCoeffs = coreNetwork.coefficients;

    double magnetizingInductance = resolve_dimensional_values(
        MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(magnetic)
            .get_magnetizing_inductance());
    // all_windings variant: one leakage entry per secondary winding (the pair
    // variant always returns a single element, silently zeroing leakage for
    // tertiary+ windings). Matches the LTspice/Ngspice exporters.
    auto leakageInductances = LeakageInductance()
        .calculate_leakage_inductance_all_windings(magnetic, Defaults().measurementFrequency)
        .get_leakage_inductance_per_winding();

    // For 3+ windings the per-secondary leakage above is only the primary-referred (star)
    // value, which ignores secondary-to-secondary coupling. The NL5 topology is an ideal
    // transformer per winding into a shared magnetizing inductance with a series leakage per
    // secondary — exactly the Erickson/Maksimovic N-port form — so the rigorous series leakage
    // is the short-circuit output inductance at each winding (all others shorted). Use the
    // extended-cantilever model to supply it. The 2-winding path keeps its validated value.
    ExtendedCantileverModel cantileverModel;
    bool useCantileverLeakage = numWindings >= 3;
    if (useCantileverLeakage) {
        cantileverModel = ExtendedCantilever::calculate(magnetic, Defaults().measurementFrequency);
    }

    // Get primary turns for reference
    double primaryTurns = static_cast<double>(coil.get_functional_description()[0].get_number_turns());

    // Check if saturation modeling is enabled
    auto& settings = Settings::GetInstance();
    bool includeSaturation = settings.get_circuit_simulator_include_saturation();
    SaturationParameters satParams;
    if (includeSaturation) {
        satParams = get_saturation_parameters(magnetic, temperature);
        // Saturation only supported for single winding (inductor) - coupled windings can't use saturating inductors
        if (satParams.valid && numWindings > 1) {
            // For transformers, fall back to linear model with warning
            // (NL5 XML comment not easily added, so just disable saturation)
            includeSaturation = false;
        }
    }

    // ---- NL5 XML generation ----
    // Node numbering scheme:
    //   0          = ground
    //   1..N       = winding positive terminal Pi+  (external)
    //   N+1..2N    = winding negative terminal Pi-  (external)
    //   50         = core node (common for all windings via ideal transformer)
    //   100+i      = internal node after Rdc (before ladder/fracpole), winding i
    //   200+i      = internal node after ladder/fracpole (before leakage L), winding i
    //   250+i      = internal node after leakage (connects to winding), winding i
    //   300+i*20+k = internal nodes within fracpole/ladder stages for winding i, stage k
    //   900+k      = internal nodes for core loss network

    int nextId = 1;   // component id counter
    std::string cmps; // accumulated <Cmp> XML

    // Core node where all windings connect via ideal transformers
    const int node_core = 50;

    auto add_R = [&](const std::string& name, int n0, int n1, double val, int px, int py, int angle=0) {
        Nl5Cmp c; c.type="R_R"; c.id=nextId++; c.name=name;
        c.node0=n0; c.node1=n1; c.valParam="r"; c.valStr=to_string_significant_positional(val);
        c.px=px; c.py=py; c.angle=angle;
        cmps += nl5_cmp_to_xml(c);
    };
    auto add_L = [&](const std::string& name, int n0, int n1, double val, int px, int py, int angle=0) {
        Nl5Cmp c; c.type="L_L"; c.id=nextId++; c.name=name;
        c.node0=n0; c.node1=n1; c.valParam="l"; c.valStr=to_string_significant_positional(val);
        c.px=px; c.py=py; c.angle=angle;
        cmps += nl5_cmp_to_xml(c);
    };
    auto add_C = [&](const std::string& name, int n0, int n1, double val, int px, int py, int angle=0) {
        Nl5Cmp c; c.type="C_C"; c.id=nextId++; c.name=name;
        c.node0=n0; c.node1=n1; c.valParam="c"; c.valStr=to_string_significant_positional(val);
        c.px=px; c.py=py; c.angle=angle;
        cmps += nl5_cmp_to_xml(c);
    };
    // NL5 saturating inductor using L_Lsat model
    // Parameters: l=initial inductance, Lsat=saturated inductance, Iknee=knee current
    auto add_Lsat = [&](const std::string& name, int n0, int n1, double L0, double Lsat, double Iknee,
                        int px, int py, int angle=0) {
        Nl5Cmp c; c.type="L_Lsat"; c.id=nextId++; c.name=name;
        c.node0=n0; c.node1=n1; c.valParam="l"; c.valStr=to_string_significant_positional(L0);
        // Lsat is the saturated (minimum) inductance
        c.extra["Lsat"] = to_string_significant_positional(Lsat);
        c.extra["Lsat_txt"] = nl5_to_eng(Lsat);
        // Iknee is the current at knee point (where saturation starts)
        c.extra["Iknee"] = to_string_significant_positional(Iknee);
        c.extra["Iknee_txt"] = nl5_to_eng(Iknee);
        c.extra["model"] = "Lsat";
        c.px=px; c.py=py; c.angle=angle;
        cmps += nl5_cmp_to_xml(c);
    };
    // NL5 Winding component (W_W): ideal transformer with turns ratio
    // node0 = winding +, node1 = winding -, node2 = core
    auto add_Winding = [&](const std::string& name, int n_plus, int n_minus, int n_core,
                           double turns, int px, int py) {
        Nl5Cmp c; c.type="W_W"; c.id=nextId++; c.name=name;
        c.node0=n_plus; c.node1=n_minus; c.node2=n_core;
        c.valParam="w"; c.valStr=std::to_string(static_cast<int>(std::round(turns)));
        c.extra["model"] = "Winding";
        c.px=px; c.py=py;
        cmps += nl5_cmp_to_xml(c);
    };

    // Layout: each winding is 80 units wide, stacked vertically
    for (size_t wi = 0; wi < numWindings; ++wi) {
        int base_y = static_cast<int>(wi) * 80;
        int is = static_cast<int>(wi) + 1;
        std::string ws = std::to_string(is);

        int node_Pplus  = static_cast<int>(wi) + 1;           // Pi+  external
        int node_Pminus = static_cast<int>(numWindings) + is;  // Pi-  external
        int node_after_rdc  = 100 + is;                        // after Rdc
        int node_after_leak = 250 + is;                        // after leakage inductance

        double Rdc = WindingLosses::calculate_effective_resistance_of_winding(magnetic, wi, 0.1, temperature);
        double numTurns = static_cast<double>(coil.get_functional_description()[wi].get_number_turns());

        // Get leakage inductance for this winding (referred to primary).
        // all_windings returns one entry per winding, indexed like LTspice/Ngspice.
        double leakageL = 0.0;
        if (wi > 0) {
            if (useCantileverLeakage) {
                // Short-circuit output inductance at this winding (all others shorted), already
                // referred to this winding — the consistent N-port series leakage L_ok.
                leakageL = ExtendedCantilever::short_circuit_output_inductance(cantileverModel, wi);
            }
            else if (wi < leakageInductances.size()) {
                leakageL = resolve_dimensional_values(leakageInductances[wi]);
                // Scale primary-referred leakage to this winding's turns.
                double turnsRatio = numTurns / primaryTurns;
                leakageL *= turnsRatio * turnsRatio;
            }
        }

        // Add port labels (external terminals for SubCir pin mapping)
        // Use "p"/"n" instead of "+"/"-" because '+' is not URL-safe and gets
        // mangled when NL5 sends component names through URL requests.
        cmps += nl5_label_to_xml(nextId++, "P"+ws+"p", node_Pplus, 0, base_y);
        cmps += nl5_label_to_xml(nextId++, "P"+ws+"n", node_Pminus, 180, base_y+40);

        // 1. Rdc (DC resistance)
        add_R("Rdc"+ws, node_Pplus, node_after_rdc, Rdc, 20, base_y);

        int node_last = node_after_rdc;

        // 2. AC loss network (LADDER)
        if (resolvedMode == CircuitSimulatorExporterCurveFittingModes::LADDER
                   && !acCoeffs.empty() && wi < acCoeffs.size() && acCoeffs[wi].size() >= 2) {
            // LADDER: coefficients are [R1, L1, R2, L2, ...] and the fitted model
            // (ladder_model) is Z = Rdc + L1||(R1 + L2||(R2 + ...)). Rdc was already
            // emitted in series (node_last). Each stage k puts L_k in parallel with
            // (R_k + rest of the ladder); the network ends at node_end.
            const auto& c = acCoeffs[wi];
            size_t stages = c.size() / 2;
            int node_end = 300 + is * 20 + 10;
            int node_curr = node_last;
            for (size_t k = 0; k < stages; ++k) {
                int px = 40 + static_cast<int>(k) * 16;
                int node_next = (k + 1 == stages) ? node_end : (300 + is * 20 + static_cast<int>(k) + 1);
                add_L("Ll"+ws+"_"+std::to_string(k), node_curr, node_end, c[2*k+1], px, base_y);
                add_R("Rl"+ws+"_"+std::to_string(k), node_curr, node_next, c[2*k], px+4, base_y+20, 90);
                node_curr = node_next;
            }
            node_last = node_end;
        } else {
            // ANALYTICAL or fallback: no AC network, node_last stays at node_after_rdc
        }

        // 3. Leakage inductance (series with winding)
        if (leakageL > 0.0 && wi > 0) {
            add_L("Lleak"+ws, node_last, node_after_leak, leakageL, 100, base_y);
            node_last = node_after_leak;
        } else {
            // No leakage for primary or if leakage is zero
            node_after_leak = node_last;
        }

        // 4. Winding (ideal transformer to core)
        // NL5 Winding: node0=+, node1=-, node2=core
        add_Winding("W"+ws, node_after_leak, node_Pminus, node_core, numTurns, 130, base_y);
    }

    // 5. Magnetizing inductance (from core to ground)
    // This represents the magnetic energy storage in the core
    if (includeSaturation && satParams.valid) {
        // Use saturating inductor model
        const double mu0 = 4e-7 * M_PI;
        double Isat = satParams.Isat;
        // Calculate gap contribution for saturated inductance
        double effectiveMuR = satParams.Lmag / (mu0 * satParams.primaryTurns * satParams.primaryTurns * satParams.Ae / satParams.le);
        double gapFactor = std::min(0.99, 1.0 / effectiveMuR);
        double Lsat = satParams.Lmag * gapFactor;  // Saturated inductance (just the gap)
        // Ensure reasonable minimum values
        if (Isat < 1e-6) Isat = 1e-6;
        if (Lsat < 1e-12) Lsat = magnetizingInductance * 0.01;
        // NL5 Lsat model: L0 is initial inductance, Lsat is saturated inductance, Iknee is knee current
        add_Lsat("Lmag", node_core, 0, magnetizingInductance, Lsat, Isat,
                 160, static_cast<int>(numWindings) * 40);
    } else {
        add_L("Lmag", node_core, 0, magnetizingInductance, 160, static_cast<int>(numWindings) * 40);
    }

    // 6. Core loss network in parallel with Lmag (node_core to ground), wired as core_shunt_network_impedance
    // evaluates it (CoreShuntNetwork layouts). Every element was checked positive and finite by
    // check_core_shunt_network; nothing is dropped here.
    if (coreLossModel.emitNetwork && coreNetwork.plan.status == CoreLossNetworkStatus::FITTED_ONE_FREQUENCY) {
        add_R("Rcore_p", node_core, 0, coreCoeffs.front(), 180, static_cast<int>(numWindings) * 40);
    }
    else if (coreLossModel.emitNetwork) {
        int y_base = static_cast<int>(numWindings) * 40;
        if (coreLossTopology_nl5 == CoreLossTopology::ROSANO) {
            // R1 + sum_k (Lk || R(k+1)) [+ Lc || (Rc + Cc)], [R1, R2, L1, ..., R(n+1), Ln(, Rc, Lc, Cc)].
            bool rlcStage = coreCoeffs.size() % 2 == 0;
            size_t numberCells = rlcStage ? (coreCoeffs.size() - 4) / 2 : (coreCoeffs.size() - 1) / 2;
            int nodeNext = 901;
            add_R("Rcore_s1", node_core, nodeNext, coreCoeffs[0], 180, y_base);
            int nodeHere = nodeNext;
            for (size_t cell = 0; cell < numberCells; ++cell) {
                std::string stage = "s" + std::to_string(cell + 2);
                nodeNext = (!rlcStage && cell + 1 == numberCells) ? 0 : 902 + static_cast<int>(cell);
                int y = y_base + 16 * static_cast<int>(cell + 1);
                add_R("Rcore_" + stage, nodeHere, nodeNext, coreCoeffs[1 + 2 * cell], 180, y);
                add_L("Lcore_" + stage, nodeHere, nodeNext, coreCoeffs[2 + 2 * cell], 184, y + 8);
                nodeHere = nodeNext;
            }
            if (rlcStage) {
                int y = y_base + 16 * static_cast<int>(numberCells + 1);
                add_L("Lcore_rlc", nodeHere, 0, coreCoeffs[2 + 2 * numberCells], 180, y);
                add_R("Rcore_rlc", nodeHere, 950, coreCoeffs[1 + 2 * numberCells], 184, y + 8);
                add_C("Ccore_rlc", 950, 0, coreCoeffs[3 + 2 * numberCells], 188, y + 16);
            }
        } else {
            // Ridley: R0 + L1 || (R1 + L2 || (R2 + ... Ln || Rn)), [R1, L1, ..., Rn, Ln, R0].
            size_t stageCount = coreCoeffs.size() / 2;
            add_R("Rcore0", node_core, 910, coreCoeffs.back(), 176, y_base);
            int node_curr = 910;
            for (size_t k = 0; k < stageCount; ++k) {
                int y_offset = y_base + static_cast<int>(k) * 16 + 8;
                int node_next = (k + 1 == stageCount) ? 0 : (900 + static_cast<int>(k) + 1);
                add_L("Lcore" + std::to_string(k), node_curr, 0, coreCoeffs[2 * k + 1], 184, y_offset);
                add_R("Rcore" + std::to_string(k + 1), node_curr, node_next, coreCoeffs[2 * k], 180, y_offset + 8);
                node_curr = node_next;
            }
        }
    }

    // ---- Assemble full XML ----
    std::ostringstream xml;
    xml << "<?xml version=\"1.0\"?>\n";
    xml << "<NL5>\n";
    xml << "  <c>Generated by OpenMagnetics - do not edit manually</c>\n";
    xml << "  <c>Component: " << escape_xml(magnetic.get_reference()) << "</c>\n";
    for (const auto& line : core_loss_model_comment_lines(coreLossModel, magnetic)) {
        xml << "  <c>" << escape_xml(line) << "</c>\n";
    }
    xml << "  <Version ver=\"3\" rev=\"18\" core=\"78\" build=\"99\" />\n";
    xml << "  <Doc>\n";
    xml << "    <Cir mode=\"2\">\n";
    xml << "      <Cmps>\n";
    xml << cmps;
    xml << "      </Cmps>\n";
    xml << "      <Scopes />\n";
    xml << "      <Scripts />\n";
    xml << "    </Cir>\n";
    xml << "  </Doc>\n";
    xml << "</NL5>\n";

    std::string result = xml.str();

    if (filePathOrFile.has_value()) {
        std::ofstream outFile(filePathOrFile.value());
        outFile << result;
    }
    return result;
}

} // namespace OpenMagnetics
