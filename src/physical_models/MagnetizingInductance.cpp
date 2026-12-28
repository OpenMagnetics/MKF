#include "physical_models/MagneticShunt.h"
#include "support/MasAccess.h"
#include "physical_models/MagnetizingInductance.h"

#include "processors/Inputs.h"
#include "physical_models/ReluctanceNetwork.h"
#include "physical_models/MagneticField.h"
#include "physical_models/Reluctance.h"
#include "physical_models/InitialPermeability.h"
#include "processors/ResultsAnalyzer.h"
#include "constructive_models/CorePiece.h"
#include "support/Settings.h"
#include "support/Utils.h"
#include "support/NumberFormat.h"
#include <sstream>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numbers>
#include <streambuf>
#include <vector>
#include "support/Exceptions.h"

namespace OpenMagnetics {

double calculate_air_inductance(int64_t numberTurnsPrimary, Core core) {

    auto bobbin = Bobbin::create_quick_bobbin(core);
    auto bobbinColumnDepth = bobbin.get_processed_description()->get_column_depth();
    auto bobbinColumnWidth = bobbin.get_processed_description()->get_column_width().value();
    auto bobbinWindingWindowWidth = bobbin.get_winding_window_dimensions()[0];
    auto bobbinWindingWindowHeight = bobbin.get_winding_window_dimensions()[1];
    auto meanLengthRadius = (bobbinColumnDepth + bobbinColumnWidth) / 2 + bobbinWindingWindowWidth / 4;

    double coilInternalArea = std::numbers::pi * pow(meanLengthRadius, 2);

    double coreColumnArea = core.get_processed_description()->get_columns()[0].get_area();

    double airAreaProportion = (coilInternalArea - coreColumnArea) / coilInternalArea;

    return Constants().vacuumPermeability * pow(numberTurnsPrimary, 2) * (coilInternalArea * airAreaProportion * 2) / bobbinWindingWindowHeight;
}

std::pair<MagnetizingInductanceOutput, SignalDescriptor> MagnetizingInductance::calculate_inductance_and_magnetic_flux_density(Magnetic magnetic, OperatingPoint* operatingPoint) {
    auto coil = magnetic.get_coil();
    if (magnetic.get_shunts() && !magnetic.get_shunts()->empty()) {
        // Magnetic shunts (MAS-RFC 0015, ABT #1176): a sheet lying in a column gap replaces part of
        // that gap's air with permeable material. Sheets that do not touch a gap leave the magnetizing
        // path alone; outsideWindow sheets throw.
        double temperature = operatingPoint ? operatingPoint->get_conditions().get_ambient_temperature() : Defaults().ambientTemperature;
        double frequency = Defaults().coreAdviserFrequencyReference;
        if (operatingPoint && !operatingPoint->get_excitations_per_winding().empty()) {
            frequency = operatingPoint->get_excitations_per_winding()[0].get_frequency();
        }
        auto core = MagneticShuntModel::apply_shunts_to_gapping(magnetic, temperature, frequency);
        return calculate_inductance_and_magnetic_flux_density(core, coil, operatingPoint);
    }
    auto core = magnetic.get_core();
    return calculate_inductance_and_magnetic_flux_density(core, coil, operatingPoint);
}



// ===================== Open-core (drum / rod) magnetizing inductance, ABT #331 =====================
// An open shape's magnetic circuit closes through the surrounding air, so the closed-circuit
// reluctance path (le/Ae of a closed core) does not apply — no closed le exists. The literature
// model is the demagnetising-factor effective permeability (Bozorth, "Ferromagnetism", 1945;
// cylinder refinements in Chen/Brug/Goldfarb, IEEE Trans. Magn. 27 (1991) 3601):
//
//     mu_rod = mu_i / (1 + N_d (mu_i - 1)),   N_d = axial factor of the equivalent spheroid.
//
// That treatment serves the ROD below. A DRUM (post + two flanges) has its own model, next to its function.
static double open_core_axial_demagnetizing_factor(double aspectLengthOverDiameter) {
    double m = aspectLengthOverDiameter;
    if (fabs(m - 1) < 1e-4) {
        return 1.0 / 3;
    }
    if (m > 1) {
        double s = sqrt(m * m - 1);
        return (1 / (m * m - 1)) * ((m / s) * log(m + s) - 1);
    }
    double s = sqrt(1 - m * m);
    return (1 / (1 - m * m)) * (1 - m * acos(m) / s);
}

// ===================== DRUM magnetizing inductance =====================
// The permeance seen by the winding is that of the air around the drum, in series with the ferrite:
//
//     1 / P = 1 / (P_outside + P_groove) + R_ferrite
//
//   P_groove:  the flux that crosses the groove from flange to flange through the winding, exact for a winding that
//              fills the groove up to the smaller flange with uniform current.
//   P_outside: the flux that returns around the flanges. It depends only on the outer shape of the drum, so it is
//              P_outside = mu0 D g(B/D, E/B, smaller/larger flange), with D the mean flange diameter. g has no closed
//              form; it is a polynomial fitted to axisymmetric field solutions of drums of infinite permeability (no
//              measured value enters it). Fit error: 0.4 % rms with equal flanges, 1.1 % rms (5 % max) with unequal ones.
//   R_ferrite: post, the radial spread of the flux in each flange, and half of each flange's thickness.
//
// Against field solutions of the 265 catalogue drums: within 4 % at mu_i 2000, 6 % at 60, 10 % at 20 and 19 % at 8. The model
// this replaces (geometric mean of two demagnetising-factor bounds) was up to 43 % away at 2000 and 88 % at 60.
// A winding that does not reach the edge of the flanges has more inductance than this: up to about 17 % for a groove
// that is one fifth full.
static double drum_outside_permeance(double firstFlangeDiameter, double secondFlangeDiameter, double height, double grooveHeight) {
    double meanDiameter = (firstFlangeDiameter + secondFlangeDiameter) / 2;
    double flangeRatio = std::min(firstFlangeDiameter, secondFlangeDiameter) / std::max(firstFlangeDiameter, secondFlangeDiameter);
    double aspect = height / meanDiameter;
    double grooveShare = grooveHeight / height;
    // Range of the field solutions; a polynomial says nothing outside it.
    if (aspect < 0.04 || aspect > 10 || grooveShare < 0.05 || grooveShare > 0.98 || flangeRatio < 0.3) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Drum proportions are outside the range of the inductance model: height over mean flange diameter " +
            std::to_string(aspect) + " (0.04 to 10), groove height over height " + std::to_string(grooveShare) +
            " (0.05 to 0.98), smaller over larger flange diameter " + std::to_string(flangeRatio) + " (0.3 to 1)");
    }
    // Rows: powers of log10(aspect). Columns: 1, ln(grooveShare), grooveShare, grooveShare^2, grooveShare^3.
    static constexpr double equalFlanges[5][5] = {
        {3.22033, -0.896481, -1.79365, 1.81684, -1.23396},
        {1.44149, 0.0287645, -1.88271, 1.25797, -0.875707},
        {1.28501, -0.257317, 0.509655, -1.75674, 0.680227},
        {1.28758, 0.024541, -1.26151, 0.682972, -0.322589},
        {1.15234, 0.261056, -2.63514, 2.936, -1.3568}};
    // Rows: d, d^2, d ln(d) with d = 1 - flangeRatio. Columns: 1, u, u^2, v, u v, v^2 with u = log10(aspect), v = grooveShare.
    static constexpr double unequalFlanges[3][6] = {
        {0.298374, 1.36455, -1.40307, 2.33031, -2.09935, -1.35442},
        {-0.891005, -1.01231, 1.42159, -2.4023, 2.40004, 1.45698},
        {-0.52256, 1.43413, -0.917287, 2.06636, -1.19746, -1.16857}};
    double u = log10(aspect);
    double v = grooveShare;
    double columns[5] = {1, log(v), v, v * v, v * v * v};
    double normalizedPermeance = 0;
    double powerOfU = 1;
    for (const auto& row : equalFlanges) {
        for (size_t index = 0; index < 5; ++index) {
            normalizedPermeance += row[index] * powerOfU * columns[index];
        }
        powerOfU *= u;
    }
    double d = 1 - flangeRatio;
    if (d > 0) {
        double rows[3] = {d, d * d, d * log(d)};
        double terms[6] = {1, u, u * u, v, u * v, v * v};
        double excess = 0;
        for (size_t row = 0; row < 3; ++row) {
            for (size_t term = 0; term < 6; ++term) {
                excess += unequalFlanges[row][term] * rows[row] * terms[term];
            }
        }
        normalizedPermeance *= 1 + excess;
    }
    return Constants().vacuumPermeability * meanDiameter * normalizedPermeance;
}

// The bare drum's two parts: the air around it and in its groove, and the ferrite the flux of that air crosses.
struct DrumCircuit {
    double airPermeance;
    double ferriteReluctance;
};

static DrumCircuit drum_circuit(Core core, double temperature) {
    auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
    for (auto required : {"A", "B", "C", "D", "E", "F"}) {
        if (dimensions.find(required) == dimensions.end()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                std::string("Open-core (drum) shape is missing dimension ") + required);
        }
    }
    // Only REAL gaps are rejected: process_gap() distributes residual bookkeeping entries onto
    // the columns of every non-toroidal core, drums included, so emptiness is not the test.
    for (auto& gap : core.get_functional_description().get_gapping()) {
        if (gap.get_type() != GapType::RESIDUAL && gap.get_length() > 1e-6) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "An open-circuit (drum) core cannot be gapped: its return path is already air");
        }
    }
    // A and A2 are the flange diameters (A2 only when they differ), F and D their thicknesses, C the post and H its bore.
    double firstFlangeDiameter = dimensions["A"];
    double secondFlangeDiameter = firstFlangeDiameter;
    if (dimensions.find("A2") != dimensions.end() && dimensions["A2"] > 0) {
        secondFlangeDiameter = dimensions["A2"];
    }
    double height = dimensions["B"];
    double postDiameter = dimensions["C"];
    double bore = (dimensions.find("H") != dimensions.end()) ? dimensions["H"] : 0.0;
    double grooveHeight = dimensions["E"];
    double smallerFlangeDiameter = std::min(firstFlangeDiameter, secondFlangeDiameter);
    if (!(bore >= 0 && postDiameter > bore && smallerFlangeDiameter > postDiameter && grooveHeight > 0 &&
          height > grooveHeight && dimensions["D"] > 0 && dimensions["F"] > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Drum dimensions do not describe a post between two flanges: flange diameters A " + std::to_string(firstFlangeDiameter) +
            " and A2 " + std::to_string(secondFlangeDiameter) + ", post C " + std::to_string(postDiameter) + ", bore H " +
            std::to_string(bore) + ", height B " + std::to_string(height) + ", groove E " + std::to_string(grooveHeight) +
            ", flange thicknesses D " + std::to_string(dimensions["D"]) + " and F " + std::to_string(dimensions["F"]) + " (m)");
    }
    double initialPermeability = InitialPermeability::get_initial_permeability(core.resolve_material(), temperature);
    double vacuumPermeability = Constants().vacuumPermeability;

    double grooveDepth = (smallerFlangeDiameter - postDiameter) / 2;
    double groovePermeance = 2 * std::numbers::pi * vacuumPermeability * grooveDepth / grooveHeight *
                             (postDiameter / 6 + grooveDepth / 4);
    double outsidePermeance = drum_outside_permeance(firstFlangeDiameter, secondFlangeDiameter, height, grooveHeight);

    double postArea = std::numbers::pi / 4 * (pow(postDiameter, 2) - pow(bore, 2));
    auto flangeLengthOverArea = [&](double diameter, double thickness) {
        return log(diameter / postDiameter) / (2 * std::numbers::pi * thickness) + thickness / 2 / postArea;
    };
    double ferriteReluctance = (grooveHeight / postArea + flangeLengthOverArea(firstFlangeDiameter, dimensions["F"]) +
                                flangeLengthOverArea(secondFlangeDiameter, dimensions["D"])) /
                               (vacuumPermeability * initialPermeability);

    return {outsidePermeance + groovePermeance, ferriteReluctance};
}

double MagnetizingInductance::calculate_open_core_magnetizing_inductance(Core core, double numberTurns, double temperature) {
    const auto drum = drum_circuit(core, temperature);
    return pow(numberTurns, 2) / (1 / drum.airPermeance + drum.ferriteReluctance);
}

// ===================== ROD magnetizing inductance (open circuit), ABT #933 =====================
// A bare cylinder has NO return limb: every line of flux that leaves one end travels back through
// the surrounding air. The closed-circuit machinery (le/Ae over one mu) has nothing to describe
// here — le does not exist — so a rod uses the same demagnetising-factor treatment the drum does
// (Bozorth, "Ferromagnetism", 1945; cylinder refinements in Chen/Brug/Goldfarb, IEEE Trans. Magn.
// 27 (1991) 3601):
//
//     mu_rod = mu_i / (1 + N_d (mu_i - 1)),   N_d = axial demagnetising factor of the ROD.
//
// N_d is a property of the ROD's own slenderness B/A and of nothing else. That is the physical
// content of an open circuit and it is worth stating plainly, because it bounds what this model
// can and cannot explain: lengthening the WINDING on a fixed rod does not change N_d.
//
// The winding length enters through the other term. The rod-core inductor is the air solenoid
// lifted by mu_rod, and an air solenoid's inductance goes as N^2 A / l_winding, so a SHORT coil
// on a long rod has more inductance per turn than a full-length one. That is the only route by
// which the coil's own geometry reaches the answer, and it is bounded: over the full rod the two
// bracket bounds below collapse onto each other and the coil length drops out entirely.
//
// Same log-midpoint bracket idiom as the drum:
//   upper: the solenoid formula on the rod cross-section at mu_rod — exact for a long thin rod
//          fully wound, optimistic for a short coil because it ignores the flux that leaves the
//          rod alongside the winding;
//   lower: series reluctance of the external air return (N_d B / mu0 A_rod) and the rod itself
//          (B / mu0 mu_i A_rod) — pessimistic for the same reason, mirrored.
// For a fully wound rod the two agree to a fraction of a percent (for N_d = 0.2, mu_i = 400 they
// differ by 0.25%), so the bracket is not doing hidden work: it only opens up as the winding is
// shortened, which is exactly where the uncertainty actually lives.
static std::pair<double, double> rod_open_core_bounds(Core core, double numberTurns,
                                                     double windingLength, double temperature) {
    auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
    for (auto required : {"A", "B"}) {
        if (dimensions.find(required) == dimensions.end()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                std::string("Open-core (rod) shape is missing dimension ") + required +
                " (a rod is A = diameter, B = length, H = optional bore)");
        }
    }
    // Only REAL gaps are rejected: process_gap() distributes residual bookkeeping entries onto
    // the columns of every non-toroidal core, rods included, so emptiness is not the test.
    for (auto& gap : core.get_functional_description().get_gapping()) {
        if (gap.get_type() != GapType::RESIDUAL && gap.get_length() > 1e-6) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "An open-circuit (rod) core cannot be gapped: its return path is already air");
        }
    }
    double rodDiameter = dimensions["A"];
    double rodLength = dimensions["B"];
    double bore = (dimensions.find("H") != dimensions.end()) ? dimensions["H"] : 0.0;
    if (rodDiameter <= 0 || rodLength <= 0) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Rod core has a non-positive diameter A or length B");
    }
    if (bore < 0 || bore >= rodDiameter) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Rod core bore H must be non-negative and smaller than the diameter A");
    }
    if (!(windingLength > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "Rod magnetizing inductance needs the axial length of the winding, and none was "
            "available; a rod imposes no groove, so the coil must state it (bobbin winding "
            "window height)");
    }
    if (windingLength > rodLength * (1 + 1e-9)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "The winding is longer (" + std::to_string(windingLength) + " m) than the rod it sits on (" +
            std::to_string(rodLength) + " m); the overhanging turns are air-cored and this model "
            "does not describe them");
    }
    double initialPermeability = InitialPermeability::get_initial_permeability(core.resolve_material(), temperature);

    double vacuumPermeability = Constants().vacuumPermeability;
    double demagnetizingFactor = open_core_axial_demagnetizing_factor(rodLength / rodDiameter);
    double rodArea = std::numbers::pi / 4 * (pow(rodDiameter, 2) - pow(bore, 2));
    double rodPermeability = initialPermeability / (1 + demagnetizingFactor * (initialPermeability - 1));

    double upperBound = vacuumPermeability * rodPermeability * rodArea / windingLength * pow(numberTurns, 2);
    double airReluctance = demagnetizingFactor * rodLength / (vacuumPermeability * rodArea);
    double ferriteReluctance = rodLength / (vacuumPermeability * initialPermeability * rodArea);
    double lowerBound = pow(numberTurns, 2) / (airReluctance + ferriteReluctance);

    return {lowerBound, upperBound};
}

double MagnetizingInductance::calculate_rod_magnetizing_inductance(Core core, double numberTurns,
                                                                  double windingLength, double temperature) {
    auto [lowerBound, upperBound] = rod_open_core_bounds(core, numberTurns, windingLength, temperature);
    return sqrt(upperBound * lowerBound);
}

// ===================== SEMI-SHIELDED DRUM, ABT #362 / #4222 =====================
// A ferrite drum closed by a magnetic-epoxy shell. The shell's permeability is low (3 to 30), so the air around the drum and
// in its groove carries a good part of the flux beside it:
//
//     1 / P = 1 / (P_air + P_shell) + R_ferrite,    P_shell = mu0 (mu - 1) A / l
//
//   P_air, R_ferrite: the bare drum's (above). The shell adds to the air it replaces, hence mu - 1: at mu = 1 this is the
//                     bare drum.
//   A:                the J x K body outside the flange circle.
//   l:                the groove, and at each end the length in which the flux enters the shell from the flange's rim,
//                     (2 w / pi) ln 2 for a wall w thick: a strip of width w with one side fed along its length and the other
//                     closed (conformal mapping). w is the wall of the round body of the same section.
//
// Against field solutions of six drums (4 to 8 mm, mu 4, 10, 26): inductance within 6 %, the shell's core loss within 11 %.
// The closed circuit this replaces (half of each flange, a corner at each end, no air) gave 33 to 66 % of the inductance.
MagnetizingInductance::SemishieldedShellPath MagnetizingInductance::get_semishielded_shell_path(Core core, double temperature) {
    auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
    for (auto required : {"A", "E", "J", "K"}) {
        if (dimensions.find(required) == dimensions.end()) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                std::string("Semi-shielded drum shape is missing dimension ") + required);
        }
    }
    const double flangeRadius = dimensions["A"] / 2;
    const double bodySection = dimensions["J"] * dimensions["K"];
    const double wall = sqrt(bodySection / std::numbers::pi) - flangeRadius;
    if (!(wall > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Semi-shielded drum: the shell leaves no section outside the flanges");
    }
    // The shell grade is material[1] (or the deprecated magneticEpoxy coating); see
    // Core::resolve_semishielded_shell_material, which throws when it is missing or contradictory.
    const double permeability = InitialPermeability::get_initial_permeability(core.resolve_semishielded_shell_material(), temperature);
    if (!(permeability >= 1)) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_MATERIAL_DATA,
            "Semi-shielded drum: the shell's relative permeability is " + std::to_string(permeability) + "; it cannot be below 1");
    }
    SemishieldedShellPath path;
    path.area = bodySection - std::numbers::pi * pow(flangeRadius, 2);
    path.length = dimensions["E"] + 2 * (2 * wall / std::numbers::pi * std::numbers::ln2);
    const double vacuumPermeance = Constants().vacuumPermeability * path.area / path.length;
    const auto drum = drum_circuit(core, temperature);
    const double permeance = drum.airPermeance + (permeability - 1) * vacuumPermeance;
    path.fluxShare = permeability * vacuumPermeance / permeance;
    path.reluctance = 1 / permeance + drum.ferriteReluctance;
    return path;
}

double MagnetizingInductance::calculate_semishielded_drum_magnetizing_inductance(Core core, double numberTurns, double temperature) {
    return pow(numberTurns, 2) / get_semishielded_shell_path(core, temperature).reluctance;
}

// ABT #576: a shielded drum and its closing ring are routinely DIFFERENT grades — WE-DPC-6040 is
// an ACME P47 MnZn drum (mu_i 3000) inside an ACME B45 NiZn ring (mu_i 450), a 6.7x difference
// across two material SYSTEMS. The grades are declared on functionalDescription.material as a
// LIST, primary piece first: ["P47", "B45"] is the drum then its ring. That field is the one the
// schema designates for analytical models; geometricalDescription is the CAD-facing view and is
// REGENERATED whenever absent, so a material declared only there would silently vanish and take
// the inductance 15% with it.
//
// A single material is not an error — the overwhelming majority of drumRing cores are one grade,
// and they keep the standard path. But a list that names MORE than two pieces is: a drumRing has
// exactly a drum and a ring, so anything else means the data does not describe this shape and we
// refuse rather than quietly using the first two.
static std::optional<CoreMaterial> resolve_drum_ring_ring_material(Core& core) {
    auto materials = core.resolve_materials();
    if (materials.size() == 1) {
        return std::nullopt;
    }
    if (materials.size() != 2) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "drumRing names " + std::to_string(materials.size()) + " materials; it has exactly two "
            "pieces (drum then ring), so the list must hold one or two entries");
    }
    return materials[1];
}

bool MagnetizingInductance::is_priced_by_family_model(Core core) {
    auto family = core.get_shape_family();
    if (family == CoreShapeFamily::DRUM || family == CoreShapeFamily::ROD || family == CoreShapeFamily::DRUM_SEMISHIELDED) {
        return true;
    }
    if (family == CoreShapeFamily::DRUM_RING) {
        return resolve_drum_ring_ring_material(core).has_value();
    }
    if (family == CoreShapeFamily::MOLDED) {
        return core.resolve_region_materials().size() > 1;
    }
    return false;
}

double MagnetizingInductance::get_flux_density_reference_area(Core core) {
    return is_priced_by_family_model(core) ? core.get_columns()[0].get_area() : core.get_effective_area();
}

// Sectioned reluctance for a two-grade shielded drum: the drum sections take the drum's mu, the
// ring sections take the ring's mu, and the two STRUCTURAL annular clearances (ABT #366/#368,
// synthesised by Core::process_gap from A/K/D/F) are added on top exactly as before. Those
// clearances carry most of the reluctance in practice, which is why the single-material
// approximation is only ~15% out on inductance — but the grades differ far more than that for
// saturation and losses, so the split still matters.
double MagnetizingInductance::calculate_drum_ring_magnetizing_inductance(Core core,
                                                                        CoreMaterial ringMaterial,
                                                                        double numberTurns,
                                                                        double temperature) {
    auto corePiece = CorePiece::factory(core.resolve_shape());
    auto mixedConstants = corePiece->get_mixed_material_constants();
    if (!mixedConstants) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "drumRing piece did not expose its split drum/ring shape constants");
    }
    double drumC1 = (*mixedConstants)[0];
    double ringC1 = (*mixedConstants)[2];
    double drumPermeability = InitialPermeability::get_initial_permeability(core.resolve_material(), temperature);
    double ringPermeability = InitialPermeability::get_initial_permeability(ringMaterial, temperature);

    double vacuumPermeability = Constants().vacuumPermeability;
    double ferriteReluctance = (drumC1 / drumPermeability + ringC1 / ringPermeability) / vacuumPermeability;

    auto reluctanceModelForGaps = ReluctanceModel::factory(Defaults().reluctanceModelDefault);
    auto clearanceOutput = reluctanceModelForGaps->get_gapping_reluctance(core, temperature);
    if (!clearanceOutput.get_gapping_reluctance()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "drumRing core has no clearance gaps between drum and ring; its gapping must hold them");
    }
    double clearanceReluctance = clearanceOutput.get_gapping_reluctance().value();

    return pow(numberTurns, 2) / (ferriteReluctance + clearanceReluctance);
}

// ABT #1002: the WE moulded families are pressed in up to three steps and each pressing can be
// its own powder -- Inner / Outer in the MAPI and MAIA lists of parts, SUB / COR / COV (base,
// post, cover) in the MXGI one. The single fitted "effective" permeability the one-grade model
// absorbs those into is not a property of any powder, and it hides the fact that the post and
// the return path saturate at different currents. Here every region takes its own grade's mu at
// its own field: R = sum_r c1_r / (mu0 mu_r(H_r)), with H_r from the flux the DC magnetizing
// current drives through the whole series circuit, B_r = phi / Ae_r, iterated (damped, so a
// steep knee cannot make it ring) until every region's mu has settled.
double MagnetizingInductance::calculate_molded_magnetizing_inductance(Core core, double numberTurns, double temperature,
                                                                      std::optional<double> frequency,
                                                                      std::optional<double> magnetizingCurrentDcBias) {
    if (core.get_shape_family() != CoreShapeFamily::MOLDED) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "per-region moulded inductance asked of a core that is not a moulded body");
    }
    auto corePiece = CorePiece::factory(core.resolve_shape());
    auto regionConstants = corePiece->get_region_shape_constants();
    if (!regionConstants) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "moulded piece did not expose its per-region shape constants");
    }
    auto regionMaterials = core.resolve_region_materials();
    if (regionMaterials.size() == 1) {
        regionMaterials = std::vector<std::optional<CoreMaterial>>(regionConstants->size(), regionMaterials[0]);
    }
    if (regionMaterials.size() != regionConstants->size()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "moulded body has " + std::to_string(regionConstants->size()) + " regions but its material "
            "list resolves to " + std::to_string(regionMaterials.size()));
    }
    if (!core.get_functional_description().get_gapping().empty()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
            "a moulded body has no discrete gaps: its distributed gap lives in the powder");
    }

    double vacuumPermeability = Constants().vacuumPermeability;
    size_t numberRegions = regionConstants->size();
    auto permeabilityAt = [&](size_t regionIndex, std::optional<double> magneticFieldDcBias) {
        if (!regionMaterials[regionIndex]) {
            return 1.0;
        }
        return InitialPermeability::get_initial_permeability(regionMaterials[regionIndex].value(), temperature,
                                                             magneticFieldDcBias, frequency);
    };
    auto reluctanceOf = [&](const std::vector<double>& permeabilities) {
        double reluctance = 0;
        for (size_t regionIndex = 0; regionIndex < numberRegions; ++regionIndex) {
            reluctance += (*regionConstants)[regionIndex].c1 / (vacuumPermeability * permeabilities[regionIndex]);
        }
        return reluctance;
    };

    std::vector<double> permeabilities(numberRegions);
    for (size_t regionIndex = 0; regionIndex < numberRegions; ++regionIndex) {
        permeabilities[regionIndex] = permeabilityAt(regionIndex, std::nullopt);
    }
    double reluctance = reluctanceOf(permeabilities);

    if (magnetizingCurrentDcBias && *magnetizingCurrentDcBias != 0) {
        bool converged = false;
        for (size_t iteration = 0; iteration < 500 && !converged; ++iteration) {
            double magneticFlux = numberTurns * fabs(*magnetizingCurrentDcBias) / reluctance;
            double worstChange = 0;
            std::vector<double> updated(numberRegions);
            for (size_t regionIndex = 0; regionIndex < numberRegions; ++regionIndex) {
                auto& region = (*regionConstants)[regionIndex];
                double regionEffectiveArea = region.c1 / region.c2;
                double magneticFluxDensity = magneticFlux / regionEffectiveArea;
                double magneticFieldDcBias = magneticFluxDensity / (vacuumPermeability * permeabilities[regionIndex]);
                double target = permeabilityAt(regionIndex, magneticFieldDcBias);
                worstChange = std::max(worstChange, fabs(target - permeabilities[regionIndex]) / permeabilities[regionIndex]);
                // Geometric damping: mu(H) is decreasing, so the undamped fixed point can
                // oscillate around a steep knee; the half-step in log space cannot.
                updated[regionIndex] = sqrt(permeabilities[regionIndex] * target);
            }
            permeabilities = updated;
            reluctance = reluctanceOf(permeabilities);
            converged = worstChange < 1e-5;
        }
        if (!converged) {
            throw std::runtime_error("per-region moulded DC-bias iteration did not converge at " +
                                     std::to_string(*magnetizingCurrentDcBias) + " A");
        }
    }
    if (std::isnan(reluctance) || reluctance <= 0) {
        throw NaNResultException("moulded per-region reluctance must be a positive number");
    }
    return pow(numberTurns, 2) / reluctance;
}

// The DC component of the current that magnetizes the core, for the per-region moulded path:
// the magnetizing current when the caller already derived one, else the winding current of a
// single-winding part. Processed data is computed from the waveform when it is absent.
static std::optional<double> excitation_dc_current(const OperatingPointExcitation& excitation) {
    std::optional<SignalDescriptor> signal;
    if (mas_access::magnetizing_current_ref(excitation)) {
        signal = excitation.get_magnetizing_current();
    }
    else if (mas_access::current_ref(excitation)) {
        signal = excitation.get_current();
    }
    if (!signal) {
        return std::nullopt;
    }
    if (signal->get_processed()) {
        return signal->get_processed()->get_offset();
    }
    if (signal->get_waveform()) {
        // Same construction as the standard path: a power-of-two resample, its harmonics on the
        // descriptor, then the processed data -- calculate_processed_data reads the harmonics.
        auto sampled = Inputs::calculate_sampled_waveform(signal->get_waveform().value(), excitation.get_frequency());
        signal->set_harmonics(Inputs::calculate_harmonics_data(signal->get_waveform().value(), sampled, excitation.get_frequency()));
        auto processed = Inputs::calculate_processed_data(*signal, sampled, false);
        return processed.get_offset();
    }
    return std::nullopt;
}

// The magnetizing current an operating point drives this core and coil with at `magnetizingInductance`,
// stamped into its first excitation; returns whether the excitation imposes the bias flux (a voltage
// whose DC comes from its own volt-seconds) rather than the bias MMF. The one decision both the
// inductance model and the gap solve read (ABT #1902): the gap solve used to take a magnetizing current
// carried in with a voltage as it came, derived for some other inductance (a converter model's
// minimum Lm), and read it against the reluctance of the target, which scaled B by their ratio.
// The stamp also says where the magnetizing current came from (ABT #1942): Faraday on the winding voltage
// (calculate_magnetizing_current, so the flux is the volt-seconds' whatever the permeability) or the circuit's
// currents (the winding current itself, an ampere-turn sum, a choke's line current: the MMF is imposed).
struct MagnetizingCurrentStamp {
    bool biasFluxImposed = false;
    bool fromVoltage = false;
    // The current of the DC anchor, when the magnetizing current was anchored on a winding current's peak (a CCM
    // flyback): Ampere holds there whatever the inductance, so its flux is the load line's (ABT #2502).
    std::optional<double> peakAnchorCurrent;
};
// Whether any winding's current flows both ways over the period. A current within Inputs::negligibleCurrentFraction of
// its peak is no current (calculate_winding_conduction), so a sign is read only where the winding conducts, whatever
// polarity its current is stored in.
static bool any_winding_current_reverses(const OperatingPoint& operatingPoint) {
    const auto conduction = Inputs::calculate_winding_conduction(operatingPoint);
    if (!conduction) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "any_winding_current_reverses: the operating point has no winding current to read a direction from");
    }
    for (size_t windingIndex = 0; windingIndex < conduction->currents.size(); ++windingIndex) {
        bool forwards = false;
        bool backwards = false;
        for (size_t pointIndex = 0; pointIndex < conduction->currents[windingIndex].size(); ++pointIndex) {
            if (conduction->conducting[windingIndex][pointIndex]) {
                (conduction->currents[windingIndex][pointIndex] > 0 ? forwards : backwards) = true;
            }
        }
        if (forwards && backwards) {
            return true;
        }
    }
    return false;
}

static MagnetizingCurrentStamp stamp_magnetizing_current(OperatingPoint* operatingPoint, Core& core, Coil& coil, std::optional<Topology> topology,
                                                         const std::optional<std::vector<double>>& requiredTurnsRatios,
                                                         double magnetizingInductance, double frequency) {
    size_t numberWindings = coil.get_functional_description().size();
    // The turns the balance test of the magnetizing current's DC sums the windings' ampere-turns with (ABT #2560): the
    // coil's when it has every winding of the circuit; for a coil lacking some (the core adviser's one-winding
    // stand-in), the design requirements' (Alf, 2026-11-25). Without either, the test throws MISSING_DATA when reached.
    auto balanceTurnsRatios = [&]() -> std::vector<double> {
        if (numberWindings < operatingPoint->get_excitations_per_winding().size() && requiredTurnsRatios) {
            return requiredTurnsRatios.value();
        }
        return coil.get_turns_ratios();
    };
    MagnetizingCurrentStamp stamp;
    // The MAS getters return copies, so the primary excitation's presence tests are read once, and the
    // excitation is copied only by the branches that edit it (nothing changes the operating point before them).
    const OperatingPointExcitation& primaryExcitation = operatingPoint->get_excitations_per_winding()[0];
    const bool hasMagnetizingCurrent = mas_access::magnetizing_current_ref(primaryExcitation).has_value();
    const bool hasVoltage = mas_access::voltage_ref(primaryExcitation).has_value();
    const bool hasCurrent = mas_access::current_ref(primaryExcitation).has_value();

    // Which excitation drives the core (Alf 2026-10-20, ABT #1814): a magnetic with more than one winding
    // in the circuit derives its magnetizing current from the voltage; a single-winding inductor uses the
    // current it is given. So a carried magnetizing current is honoured as it comes when there is no
    // voltage to derive one from (a converter model's DMC sum, say), and, with a voltage, only on a
    // single-winding inductor that carries no winding current (its given current is that magnetizing
    // current; with a winding current the branch below makes that current the magnetizing current).
    // With several windings a carried one is derived again from the voltage (V = L * dI/dt) at the
    // inductance evaluated here, whoever stamped it: one made for another inductance (a converter
    // model's minimum Lm, an earlier pass of this model round-tripped through JSON) scales B by the ratio
    // of the two (ABT #1902).
    bool singleWindingInductor = numberWindings == 1 && operatingPoint->get_excitations_per_winding().size() == 1;
    if (hasMagnetizingCurrent && (!hasVoltage || (singleWindingInductor && !hasCurrent))) {
        OperatingPointExcitation excitation = primaryExcitation;
        // Already set — skip derivation. But upstream callers
        // (MagneticField::get_magnetic_field_strength_gap and
        // siblings) persist a *compressed* magnetizing_current
        // (compress=true), which keeps only inflection points
        // — typically a non-power-of-2 size like 23 for a
        // triangular waveform. Resample to a dense
        // power-of-2 waveform so the size-check gate below
        // and the downstream FFT pipeline see a standardized
        // contract.
        auto presetMc = excitation.get_magnetizing_current().value();
        if (mas_access::waveform_ref(presetMc)) {
            auto presetWaveform = presetMc.get_waveform().value();
            if (presetWaveform.get_data().size() > 0 && !is_size_power_of_2(presetWaveform.get_data())) {
                if (!mas_access::time_ref(presetWaveform)) {
                    auto stdMc = Inputs::standardize_waveform(presetMc, excitation.get_frequency());
                    presetWaveform = stdMc.get_waveform().value();
                }
                auto sampled = Inputs::calculate_sampled_waveform(presetWaveform, excitation.get_frequency());
                presetMc.set_waveform(sampled);
                presetMc.set_harmonics(Inputs::calculate_harmonics_data(presetWaveform, sampled, excitation.get_frequency()));
                presetMc.set_processed(Inputs::calculate_processed_data(presetMc, sampled, false));
                excitation.set_magnetizing_current(presetMc);
                operatingPoint->get_mutable_excitations_per_winding()[0] = excitation;
            }
            else if (!mas_access::harmonics_ref(presetMc)) {
                // Waveform is already power-of-2 but harmonics are missing (e.g. loaded from JSON
                // with harmonics:null). Compute them so downstream frequency-domain paths work.
                // Also recompute processed to avoid stale fields from the loaded JSON.
                auto sampled = Inputs::calculate_sampled_waveform(presetWaveform, excitation.get_frequency());
                presetMc.set_harmonics(Inputs::calculate_harmonics_data(presetWaveform, sampled, excitation.get_frequency()));
                presetMc.set_processed(Inputs::calculate_processed_data(presetMc, sampled, false));
                excitation.set_magnetizing_current(presetMc);
                operatingPoint->get_mutable_excitations_per_winding()[0] = excitation;
            }
        }
    }
    // One winding in the CIRCUIT: its current is the magnetizing current. The
    // coil's winding count does not say that: the core adviser judges cores with a
    // one-winding stand-in coil whose secondaries are added only once a core is
    // chosen. Asking the coil made the primary's whole current, load included, the
    // magnetizing current of every transformer at the core stage (a 228 W forward
    // transformer: 0.4-1.7 T and core temperatures of thousands of degrees instead
    // of 0.05-0.3 T from its volt-seconds), so the operating point decides.
    else if (singleWindingInductor && hasCurrent) {
        Inputs::set_current_as_magnetizing_current(operatingPoint);
    }
    // CMC check must come BEFORE is_multiport_inductor. CMCs
    // have every winding on the same isolation side (L, N, PE
    // all primary-side mains), which makes is_multiport_inductor
    // return true — wrongly routing to the multiport path that
    // uses the primary winding's raw current (DM + CM) as
    // magnetizing current. That pumps the DM line current into
    // the core flux calculation and overstates B by the ratio
    // I_line / I_cm. The correct CMC path averages the winding
    // currents and drops the DM DC offset.
    // A multi-winding differential-mode choke: every winding carries the line current
    // into its dot, so the core sees their sum (the line-frequency current with its
    // switching ripple, sampled as given). Its windings' currents match like a CMC's,
    // so the topology must be checked before the CMC branch, which would replace the
    // line current with a triangle of its whole swing at the ripple frequency.
    else if (topology == Topology::DIFFERENTIAL_MODE_CHOKE && Inputs::can_be_differential_mode_choke(*operatingPoint, true)) {
        OperatingPointExcitation excitation = primaryExcitation;
        auto magnetizingCurrent = Inputs::get_differential_mode_choke_magnetizing_current(*operatingPoint);
        excitation.set_magnetizing_current(magnetizingCurrent);
        operatingPoint->get_mutable_excitations_per_winding()[0] = excitation;
    }
    // The coil's isolation sides, when it has every winding of the circuit: windings on
    // different sides oppose, so identical currents on them are a transformer's (ABT #1467).
    else if (Inputs::can_be_common_mode_choke(*operatingPoint,
                 numberWindings < operatingPoint->get_excitations_per_winding().size()
                     ? std::optional<std::vector<IsolationSide>>()
                     : std::optional<std::vector<IsolationSide>>(coil.get_isolation_sides()))
             && core.get_type() == CoreType::TOROIDAL) {
        OperatingPointExcitation excitation = primaryExcitation;
        auto magnetizingCurrent = Inputs::get_common_mode_choke_magnetizing_current(*operatingPoint);
        excitation.set_magnetizing_current(magnetizingCurrent);
        operatingPoint->get_mutable_excitations_per_winding()[0] = excitation;
    }
    // A coil with fewer windings than the circuit (the stand-in above) has no
    // isolation sides for the windings it lacks: its own single PRIMARY would read
    // as "every winding on one side" and route a transformer to the multiport
    // inductor path. Without them the circuit's waveforms decide (flyback labels);
    // a transformer goes on to the volt-second path, whose DC-offset rule does not
    // read the turns ratios once the operating point has several windings.
    else if (Inputs::is_multiport_inductor(*operatingPoint,
                 numberWindings < operatingPoint->get_excitations_per_winding().size()
                     ? std::optional<std::vector<IsolationSide>>()
                     : std::optional<std::vector<IsolationSide>>(coil.get_isolation_sides()))) {
        // From the voltage, the turns reach only the balance test (balanceTurnsRatios); the ampere-turn sum keeps the coil's.
        auto magnetizingCurrent = Inputs::get_multiport_inductor_magnetizing_current(*operatingPoint, magnetizingInductance,
            Inputs::is_multiport_inductor_magnetizing_current_from_voltage(primaryExcitation) ? balanceTurnsRatios() : coil.get_turns_ratios(),
            numberWindings < operatingPoint->get_excitations_per_winding().size()
                ? std::optional<std::vector<IsolationSide>>()
                : std::optional<std::vector<IsolationSide>>(coil.get_isolation_sides()), &stamp.peakAnchorCurrent);
        // Edited in place, after everything that can throw: only its magnetizing current changes (the copy of the
        // whole excitation, written back over itself, copied every waveform it carries).
        stamp.fromVoltage = Inputs::is_multiport_inductor_magnetizing_current_from_voltage(primaryExcitation);
        operatingPoint->get_mutable_excitations_per_winding()[0].set_magnetizing_current(std::move(magnetizingCurrent));
    }
    else if (hasVoltage) {
        // Edited in place: only its magnetizing current changes, after everything that can throw (the copy of the
        // whole excitation, written back over itself, was a copy of every waveform it carries).
        auto& excitation = operatingPoint->get_mutable_excitations_per_winding()[0];
        auto sampledVoltageWaveform = Inputs::calculate_sampled_waveform(mas_access::waveform_ref(mas_access::voltage_ref(excitation).value()).value(), frequency);

        auto turnsRatios = coil.get_turns_ratios();
        bool addOffset = Inputs::include_dc_offset_into_magnetizing_current(*operatingPoint, turnsRatios);
        stamp.biasFluxImposed = !addOffset;
        stamp.fromVoltage = true;

        // The coil's isolation sides sign the windings' net ampere-turns (ABT #2560) when it has a winding for every
        // excitation; otherwise MKF's index convention, as for the multiport inductor above. Their turns: balanceTurnsRatios.
        auto magnetizingCurrent = Inputs::calculate_magnetizing_current(*operatingPoint, 0, magnetizingInductance, balanceTurnsRatios(), false,
                                                                        sampledVoltageWaveform, &stamp.peakAnchorCurrent,
            numberWindings < operatingPoint->get_excitations_per_winding().size()
                ? std::optional<std::vector<IsolationSide>>()
                : std::optional<std::vector<IsolationSide>>(coil.get_isolation_sides()));

        auto sampledMagnetizingCurrentWaveform = Inputs::calculate_sampled_waveform(magnetizingCurrent.get_waveform().value(), excitation.get_frequency());
        // Replace the stored waveform with the resampled (power-of-2)
        // version so the size-check gate below (and any downstream
        // FFT pipeline) sees a standardized contract.
        magnetizingCurrent.set_waveform(sampledMagnetizingCurrentWaveform);
        // The harmonics calculate_magnetizing_current set are kept: it computed them
        // from the current's knots where it had them (ABT #1460), which this resample
        // no longer carries.
        magnetizingCurrent.set_processed(Inputs::calculate_processed_data(magnetizingCurrent, sampledMagnetizingCurrentWaveform, false));

        excitation.set_magnetizing_current(std::move(magnetizingCurrent));
    }
    return stamp;
}

// ABT #362/#331: the drum-family paths below return early with their own inductance model, so
// they must ALSO produce the magnetic flux density this function is contracted to return —
// MagneticSimulator feeds result.second straight into the core-loss stage, and a default-
// constructed SignalDescriptor makes IGSE throw bad_optional_access deep inside
// Inputs::get_magnetic_flux_density_peak_to_peak, naming nothing. Same construction as the
// main path: flux from the magnetizing current through the driving-point reluctance, then
// divided by the flux-carrying area.
static SignalDescriptor calculate_flux_density_for_family_model(double magnetizingInductance,
                                                                double numberTurns,
                                                                double fluxCarryingArea,
                                                                OperatingPoint* operatingPoint) {
    SignalDescriptor magneticFluxDensity;
    if (!operatingPoint || operatingPoint->get_mutable_excitations_per_winding().empty() ||
        !operatingPoint->get_mutable_excitations_per_winding()[0].get_magnetizing_current()) {
        return magneticFluxDensity;
    }
    return MagnetizingInductance::calculate_magnetic_flux_density_from_inductance(
        magnetizingInductance, numberTurns, fluxCarryingArea, operatingPoint);
}

SignalDescriptor MagnetizingInductance::calculate_magnetic_flux_density_from_inductance(double magnetizingInductance,
                                                                                       double numberTurns,
                                                                                       double fluxCarryingArea,
                                                                                       OperatingPoint* operatingPoint) {
    if (!operatingPoint || operatingPoint->get_mutable_excitations_per_winding().empty() ||
        !operatingPoint->get_mutable_excitations_per_winding()[0].get_magnetizing_current()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "Flux density from inductance: the operating point carries no magnetizing current");
    }
    if (!(magnetizingInductance > 0) || !(numberTurns > 0) || !(fluxCarryingArea > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Flux density from inductance: inductance, turns and area must be positive (L=" +
            std::to_string(magnetizingInductance) + " H, N=" + std::to_string(numberTurns) +
            ", A=" + std::to_string(fluxCarryingArea) + " m2)");
    }
    double drivingPointReluctance = pow(numberTurns, 2) / magnetizingInductance;
    auto magneticFlux = OpenMagnetics::MagneticField::calculate_magnetic_flux(
        operatingPoint->get_mutable_excitations_per_winding()[0].get_magnetizing_current().value(),
        drivingPointReluctance, numberTurns, operatingPoint->get_mutable_excitations_per_winding()[0].get_frequency());
    return OpenMagnetics::MagneticField::calculate_magnetic_flux_density(magneticFlux, fluxCarryingArea);
}

// ABT #2394. The DC is the time average of B, which is its zero-frequency harmonic. The processed offset is the
// waveform's midpoint, (max + min) / 2, which differs from the average for any asymmetric ripple: a zero-mean
// duty-0.25 triangle has a midpoint far from zero and no DC at all, and read as a bias it drove the solve into
// saturation. The harmonics come from the exact samples or knots (ABT #1460); the stored waveform may be compressed
// to its corners, whose trapezoid average is not exact.
// A line-frequency swing under the switching cycles biases the core like DC, at its peak: the inductance the circuit
// can count on is the one at the largest line bias. That peak is read on the record's envelope, its cycle-averaged
// flux density. The model used to take the largest harmonic below the switching frequency (or the DC, when larger):
// the envelope's peak for a sine, but for a rectified sine (a CCM PFC choke, 0 -> peak at twice the line frequency)
// the DC is 2/pi of the peak and every harmonic is smaller, so the choke was judged at 64 % of its peak line current
// (a High Flux 60 toroid at 22.5 A peak: 92.4 uH reported, 77.2 uH at the peak). The gap solve took the processed
// offset: ~0 for a sine line swing and half the peak for a rectified one, so a gap it had just solved missed its
// target under the model.
double MagnetizingInductance::calculate_bias_flux_density(const SignalDescriptor& magneticFluxDensity, double switchingFrequency) {
    if (!mas_access::harmonics_ref(magneticFluxDensity)) {
        throw std::runtime_error("magneticFluxDensity has no harmonics — upstream magnetizing_current must provide a populated harmonics block (preset waveform missing harmonics?)");
    }
    const auto& harmonics = mas_access::harmonics_ref(magneticFluxDensity).value();
    if (harmonics.get_amplitudes().empty() || harmonics.get_frequencies().size() != harmonics.get_amplitudes().size()) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "DC-bias flux density: the flux density has " + std::to_string(harmonics.get_amplitudes().size()) + " harmonic amplitudes and " +
            std::to_string(harmonics.get_frequencies().size()) + " harmonic frequencies");
    }
    const double timeAverageMagnitude = harmonics.get_amplitudes()[0];
    // Switching cycles ride on a slower swing only when the signal's fundamental lies below the switching frequency.
    if (harmonics.get_frequencies().size() < 2 || !(harmonics.get_frequencies()[1] < switchingFrequency)) {
        return timeAverageMagnitude;
    }
    if (!mas_access::waveform_ref(magneticFluxDensity) || !mas_access::time_ref(mas_access::waveform_ref(magneticFluxDensity).value())) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "DC-bias flux density: the flux density of a line-cycle record (switching at " + std::to_string(switchingFrequency) +
            " Hz on a " + std::to_string(harmonics.get_frequencies()[1]) + " Hz swing) needs a waveform with a time axis");
    }
    const auto& waveform = mas_access::waveform_ref(magneticFluxDensity).value();
    const auto& time = mas_access::time_ref(waveform).value();
    const auto& data = waveform.get_data();
    auto valleys = Inputs::find_switching_cycle_valleys(time, data);
    if (valleys) {
        // One switching period per cycle, as the core-loss split reads them (Inputs::regularize_switching_cycle_valleys,
        // ABT #2522, Alf 2026-11-27).
        valleys = Inputs::regularize_switching_cycle_valleys(time, data, valleys.value());
    }
    if (!valleys) {
        // The excitation switches above this signal's fundamental, but the flux density itself carries no switching
        // cycles to average (a DMC's magnetizing current is its line swing alone): the swing is the envelope. Its
        // largest component below the switching frequency, or the time average when that is larger, as before
        // ABT #2394.
        double lowFrequencyBias = timeAverageMagnitude;
        for (size_t i = 1; i + 1 < harmonics.get_frequencies().size(); ++i) {
            if (harmonics.get_frequencies()[i] >= switchingFrequency) {
                break;
            }
            lowFrequencyBias = std::max(lowFrequencyBias, harmonics.get_amplitudes()[i]);
        }
        return lowFrequencyBias;
    }
    double envelopePeak = std::numeric_limits<double>::lowest();
    for (auto cycleAverage : Inputs::calculate_switching_cycles_envelope(time, data, valleys.value())) {
        envelopePeak = std::max(envelopePeak, fabs(cycleAverage));
    }
    return envelopePeak;
}

namespace {
// The turns solve's trial evaluations (calculate_number_turns_at_operating_point) read only the inductance; of the flux
// density, the solve reads only its answer's processed peak. A line-cycle record's flux density in those evaluations
// skips its harmonics (one FFT of the whole record per evaluation) when computing them cannot throw: its samples are all
// finite and an earlier evaluation of the same solve computed them on the same time axis, sample count, frequency and
// harmonics settings, which are everything their checks read besides the finiteness of the samples. The solve computes
// its answer's harmonics before it reads the flux density.
struct LineCycleHarmonicsSignature {
    std::vector<double> time;
    size_t numberSamples;
    double frequency;
    bool trimHarmonics;
    double windingLossesHarmonicTolerance;
    size_t numberPointsSampledWaveforms;
    bool operator==(const LineCycleHarmonicsSignature&) const = default;
};
struct LineCycleHarmonicsDeferral {
    // The model whose turns solve is running on this thread: only its evaluations may skip.
    const MagnetizingInductance* model = nullptr;
    std::optional<LineCycleHarmonicsSignature> computedOn;
    // Set by every calculate_inductance_and_magnetic_flux_density(Core, Coil, ...) of that model: whether the flux density it
    // returned lacks its harmonics, and the frequency to compute them at.
    bool lastSkipped = false;
    double lastFrequency = 0;
};
thread_local LineCycleHarmonicsDeferral lineCycleHarmonicsDeferral;
}  // namespace

std::pair<MagnetizingInductanceOutput, SignalDescriptor> MagnetizingInductance::calculate_inductance_and_magnetic_flux_density(Core core, Coil coil, OperatingPoint* operatingPoint) {
    _lastDcBiasPoint.reset();
    const bool harmonicsDeferrable = lineCycleHarmonicsDeferral.model == this;
    if (harmonicsDeferrable) {
        lineCycleHarmonicsDeferral.lastSkipped = false;
    }
    // Every path below reads the effective area / columns from the processed
    // description. A core deserialized as a Magnetic member (from_json never
    // processes it) can arrive without one; `->` on the empty optional was UB and
    // read an area of 0, so the flux density came out as flux / 0 and surfaced far
    // away as "Waveform data contains NaN" (web builder, 2026-09-24). Say what is
    // missing instead.
    if (!core.get_processed_description()) {
        throw CoreNotProcessedException("core '" + core.get_name().value_or("unnamed") +
                                        "', needed for the magnetizing inductance");
    }

    // ABT #417: a drumRing core's two structural annular-clearance gaps are DERIVED
    // (Core::process_gap synthesizes them from A/K/D/F — nothing is ever hand-authored
    // in functionalDescription.gapping for this family, unlike a normal gapped E-core).
    // Core's free from_json (used whenever a Core is deserialized as a MEMBER — e.g.
    // Magnetic::from_json, which every PyOM/WASM binding reaches) never calls
    // process_data()/process_gap(), unlike the Core(json) constructor. A drumRing core
    // arriving here via that path has gapping==[] and ReluctanceModel::get_gapping_reluctance
    // silently treats "empty" as "no gap" instead of "not yet derived", dropping the
    // dominant reluctance term and reporting an inductance 3.8-10.7x too high. gapping is
    // NEVER legitimately empty for this family (single- or dual-material), so self-heal
    // unconditionally here — process_gap() is idempotent and a no-op if already derived.
    if (core.get_shape_family() == CoreShapeFamily::DRUM_RING && core.get_functional_description().get_gapping().empty()) {
        core.process_gap_or_throw();
    }

    // Semi-shielded drums (ABT #362): mixed-material sectioned reluctance, drum mu + glue mu.
    if (core.get_shape_family() == CoreShapeFamily::DRUM_SEMISHIELDED) {
        double semishieldedTemperature = operatingPoint ? operatingPoint->get_conditions().get_ambient_temperature()
                                                        : Defaults().ambientTemperature;
        double numberTurnsSemishielded = coil.get_functional_description()[0].get_number_turns();
        double semishieldedInductance = calculate_semishielded_drum_magnetizing_inductance(core, numberTurnsSemishielded, semishieldedTemperature);
        MagnetizingInductanceOutput semishieldedOutput;
        DimensionWithTolerance semishieldedWithTolerance;
        semishieldedWithTolerance.set_nominal(semishieldedInductance);
        // Provisional envelope: unvalidated against the vendor set yet — the heimdall 290-part
        // sweep (ABT #362 acceptance) pins this; tighten when it lands.
        semishieldedWithTolerance.set_minimum(semishieldedInductance * 0.8);
        semishieldedWithTolerance.set_maximum(semishieldedInductance * 1.2);
        semishieldedOutput.set_magnetizing_inductance(semishieldedWithTolerance);
        semishieldedOutput.set_method_used("SemiShieldedMixedSectionReluctance");
        semishieldedOutput.set_origin(ResultOrigin::SIMULATION);
        std::pair<MagnetizingInductanceOutput, SignalDescriptor> semishieldedResult;
        semishieldedResult.first = semishieldedOutput;
        // Flux crosses the post: the drum's own central column carries it.
        semishieldedResult.second = calculate_flux_density_for_family_model(
            semishieldedInductance, numberTurnsSemishielded,
            get_flux_density_reference_area(core), operatingPoint);
        return semishieldedResult;
    }

    // Shielded drums whose ring is a different grade from the drum (ABT #576). Gated on a
    // distinct ring grade actually being declared: with one grade this is a no-op and the core
    // falls through to the standard path below, so nothing already validated changes.
    if (core.get_shape_family() == CoreShapeFamily::DRUM_RING) {
        auto ringMaterial = resolve_drum_ring_ring_material(core);
        if (ringMaterial) {
            double drumRingTemperature = operatingPoint ? operatingPoint->get_conditions().get_ambient_temperature()
                                                        : Defaults().ambientTemperature;
            double numberTurnsDrumRing = coil.get_functional_description()[0].get_number_turns();
            double drumRingInductance = calculate_drum_ring_magnetizing_inductance(
                core, ringMaterial.value(), numberTurnsDrumRing, drumRingTemperature);
            MagnetizingInductanceOutput drumRingOutput;
            DimensionWithTolerance drumRingWithTolerance;
            drumRingWithTolerance.set_nominal(drumRingInductance);
            drumRingWithTolerance.set_minimum(drumRingInductance * 0.8);
            drumRingWithTolerance.set_maximum(drumRingInductance * 1.2);
            drumRingOutput.set_magnetizing_inductance(drumRingWithTolerance);
            drumRingOutput.set_method_used("DrumRingMixedSectionReluctance");
            drumRingOutput.set_origin(ResultOrigin::SIMULATION);
            std::pair<MagnetizingInductanceOutput, SignalDescriptor> drumRingResult;
            drumRingResult.first = drumRingOutput;
            // Flux crosses the post, same as every other drum-family model here.
            drumRingResult.second = calculate_flux_density_for_family_model(
                drumRingInductance, numberTurnsDrumRing,
                get_flux_density_reference_area(core), operatingPoint);
            return drumRingResult;
        }
    }

    // Moulded bodies pressed from more than one powder (ABT #1002). Gated on the material list
    // actually resolving to more than one region, so every single-grade moulded core keeps the
    // standard path below unchanged.
    if (core.get_shape_family() == CoreShapeFamily::MOLDED && core.resolve_region_materials().size() > 1) {
        double moldedTemperature = operatingPoint ? operatingPoint->get_conditions().get_ambient_temperature()
                                                  : Defaults().ambientTemperature;
        double numberTurnsMolded = coil.get_functional_description()[0].get_number_turns();
        // The same reference frequency the standard path evaluates mu at when no operating point
        // is given, so a body that lists one grade three times reproduces the single-grade result.
        std::optional<double> moldedFrequency = Defaults().coreAdviserFrequencyReference;
        std::optional<double> moldedDcBias;
        if (operatingPoint && !operatingPoint->get_excitations_per_winding().empty()) {
            auto excitation = Inputs::get_primary_excitation(*operatingPoint);
            moldedFrequency = excitation.get_frequency();
            moldedDcBias = excitation_dc_current(excitation);
        }
        double moldedInductance = calculate_molded_magnetizing_inductance(
            core, numberTurnsMolded, moldedTemperature, moldedFrequency, moldedDcBias);
        MagnetizingInductanceOutput moldedOutput;
        DimensionWithTolerance moldedWithTolerance;
        moldedWithTolerance.set_nominal(moldedInductance);
        moldedWithTolerance.set_minimum(moldedInductance * 0.8);
        moldedWithTolerance.set_maximum(moldedInductance * 1.2);
        moldedOutput.set_magnetizing_inductance(moldedWithTolerance);
        moldedOutput.set_method_used("MoldedPerRegionReluctance");
        moldedOutput.set_origin(ResultOrigin::SIMULATION);
        std::pair<MagnetizingInductanceOutput, SignalDescriptor> moldedResult;
        moldedResult.first = moldedOutput;
        // Flux crosses the post, the region with the smallest section.
        moldedResult.second = calculate_flux_density_for_family_model(
            moldedInductance, numberTurnsMolded, get_flux_density_reference_area(core), operatingPoint);
        return moldedResult;
    }

    // Rods (ABT #933): the most open shape there is — a bare cylinder with no return limb at all.
    // Its demagnetising model needs one thing a drum's does not, the axial length of the winding,
    // because a rod has no groove to imply it. That length is the coil's, so it is read here where
    // the coil is in scope and passed in; there is no default and no guess.
    if (core.get_shape_family() == CoreShapeFamily::ROD) {
        double rodTemperature = operatingPoint ? operatingPoint->get_conditions().get_ambient_temperature()
                                               : Defaults().ambientTemperature;
        double numberTurnsRod = coil.get_functional_description()[0].get_number_turns();
        double windingLength = coil.resolve_bobbin().get_winding_window_dimensions(0)[1];
        auto [rodLowerBound, rodUpperBound] = rod_open_core_bounds(core, numberTurnsRod, windingLength, rodTemperature);
        double rodInductance = sqrt(rodUpperBound * rodLowerBound);
        MagnetizingInductanceOutput rodOutput;
        DimensionWithTolerance rodWithTolerance;
        rodWithTolerance.set_nominal(rodInductance);
        // The two PHYSICAL bounds are themselves the honest uncertainty statement for this
        // geometry — no pinned percentage. Unlike the drum's validated +-12% this is not a
        // constant: it collapses to nothing on a fully wound rod and opens as the coil shortens,
        // which is exactly where the model's real uncertainty lives.
        rodWithTolerance.set_minimum(rodLowerBound);
        rodWithTolerance.set_maximum(rodUpperBound);
        rodOutput.set_magnetizing_inductance(rodWithTolerance);
        rodOutput.set_method_used("RodOpenCoreDemagnetizingFactor");
        rodOutput.set_origin(ResultOrigin::SIMULATION);
        std::pair<MagnetizingInductanceOutput, SignalDescriptor> rodResult;
        rodResult.first = rodOutput;
        // Flux crosses the rod itself (the bore is already subtracted from its column area).
        rodResult.second = calculate_flux_density_for_family_model(
            rodInductance, numberTurnsRod, get_flux_density_reference_area(core), operatingPoint);
        return rodResult;
    }

    // Open shapes (drums, rods): route to the open-core model — the closed-circuit reluctance
    // machinery below would silently drop the dominant air-return reluctance (ABT #331).
    if (core.get_shape_family() == CoreShapeFamily::DRUM) {
        double openCoreTemperature = operatingPoint ? operatingPoint->get_conditions().get_ambient_temperature()
                                                    : Defaults().ambientTemperature;
        double numberTurnsOpenCore = coil.get_functional_description()[0].get_number_turns();
        double openCoreInductance = calculate_open_core_magnetizing_inductance(core, numberTurnsOpenCore, openCoreTemperature);
        MagnetizingInductanceOutput openCoreOutput;
        DimensionWithTolerance openCoreWithTolerance;
        openCoreWithTolerance.set_nominal(openCoreInductance);
        // The spread left open by the model: how far the winding fills the groove (see drum_outside_permeance).
        openCoreWithTolerance.set_minimum(openCoreInductance * 0.88);
        openCoreWithTolerance.set_maximum(openCoreInductance * 1.12);
        openCoreOutput.set_magnetizing_inductance(openCoreWithTolerance);
        openCoreOutput.set_method_used("DrumOutsidePermeance");
        openCoreOutput.set_origin(ResultOrigin::SIMULATION);
        std::pair<MagnetizingInductanceOutput, SignalDescriptor> openCoreResult;
        openCoreResult.first = openCoreOutput;
        // Flux crosses the drum post (the bore is already subtracted from its column area).
        openCoreResult.second = calculate_flux_density_for_family_model(
            openCoreInductance, numberTurnsOpenCore,
            get_flux_density_reference_area(core), operatingPoint);
        return openCoreResult;
    }


    double frequency = Defaults().coreAdviserFrequencyReference;
    double temperature = Defaults().ambientTemperature;

    if (operatingPoint) {

        temperature = operatingPoint->get_conditions().get_ambient_temperature();
        if (operatingPoint->get_mutable_excitations_per_winding().size() > 0) {
            frequency = operatingPoint->get_mutable_excitations_per_winding()[0].get_frequency();
            // Standardized in place: both computed first, so a throw leaves the operating point as it was.
            auto& primaryExcitation = operatingPoint->get_mutable_excitations_per_winding()[0];
            // A signal that already has a waveform with a time axis is returned by standardize_waveform exactly as
            // it is, so it is neither copied nor stored back.
            auto needsStandardizing = [](const std::optional<SignalDescriptor>& signal) {
                return signal && !(mas_access::waveform_ref(*signal) && mas_access::time_ref(*(mas_access::waveform_ref(*signal))));
            };
            std::optional<SignalDescriptor> standardizedCurrent;
            std::optional<SignalDescriptor> standardizedVoltage;
            if (needsStandardizing(mas_access::current_ref(primaryExcitation))) {
                standardizedCurrent = OpenMagnetics::Inputs::standardize_waveform(mas_access::current_ref(primaryExcitation).value(), frequency);
            }
            if (needsStandardizing(mas_access::voltage_ref(primaryExcitation))) {
                standardizedVoltage = OpenMagnetics::Inputs::standardize_waveform(mas_access::voltage_ref(primaryExcitation).value(), frequency);
            }
            if (standardizedCurrent) {
                primaryExcitation.set_current(std::move(standardizedCurrent));
            }
            if (standardizedVoltage) {
                primaryExcitation.set_voltage(std::move(standardizedVoltage));
            }

            Inputs::make_waveform_size_power_of_two(operatingPoint);
        }
    }

    std::pair<MagnetizingInductanceOutput, SignalDescriptor> result;
    size_t numberWindings = coil.get_functional_description().size();
    double numberTurnsPrimary = coil.get_functional_description()[0].get_number_turns();
    double effectiveArea = core.get_processed_description()->get_effective_parameters().get_effective_area();
    OpenMagnetics::InitialPermeability initialPermeability;
    double currentInitialPermeability;

    ReluctanceModels reluctanceModelEnum;
    from_json(_models["gapReluctance"], reluctanceModelEnum);
    auto reluctanceModel = OpenMagnetics::ReluctanceModel::factory(reluctanceModelEnum);
    double currentTotalReluctance;
    double modifiedTotalReluctance = 0;
    double modifiedMagnetizingInductance = 5e-3;


    if (operatingPoint) {
        if (operatingPoint->get_mutable_excitations_per_winding().size() > 0) {
            // Presence read once (the MAS getters return copies); the edits below never change it.
            const bool hasVoltage = mas_access::voltage_ref(operatingPoint->get_excitations_per_winding()[0]).has_value();
            const bool hasCurrent = mas_access::current_ref(operatingPoint->get_excitations_per_winding()[0]).has_value();
            const bool hasMagnetizingCurrent = mas_access::magnetizing_current_ref(operatingPoint->get_excitations_per_winding()[0]).has_value();
            if (!hasVoltage) {
                // Read in place; copied only when the current is resampled.
                if (!is_size_power_of_2(mas_access::waveform_ref(mas_access::current_ref(operatingPoint->get_excitations_per_winding()[0]).value()).value().get_data())) {
                    auto current = operatingPoint->get_mutable_excitations_per_winding()[0].get_current().value();
                    auto currentWaveform = current.get_waveform().value();
                    auto currentSampledWaveform = Inputs::calculate_sampled_waveform(currentWaveform, frequency);
                    current.set_waveform(currentSampledWaveform);
                    operatingPoint->get_mutable_excitations_per_winding()[0].set_current(current);
                }
            }

            if (hasVoltage) {
                const auto& aux = mas_access::waveform_ref(mas_access::voltage_ref(operatingPoint->get_excitations_per_winding()[0]).value()).value();
                if (aux.get_data().size() > 0 && ((aux.get_data().size() & (aux.get_data().size() - 1)) != 0)) {
                    throw std::invalid_argument("voltage_data vector size is not a power of 2");
                }
            }
            if (hasCurrent) {
                const auto& aux = mas_access::waveform_ref(mas_access::current_ref(operatingPoint->get_excitations_per_winding()[0]).value()).value();
                if (aux.get_data().size() > 0 && ((aux.get_data().size() & (aux.get_data().size() - 1)) != 0)) {
                    throw std::invalid_argument("current_data vector size is not a power of 2");
                }
            }
            if (!hasVoltage) {
                if (!hasMagnetizingCurrent) {
                    Inputs::set_current_as_magnetizing_current(operatingPoint);
                }
                const auto& aux = mas_access::waveform_ref(mas_access::magnetizing_current_ref(operatingPoint->get_excitations_per_winding()[0]).value()).value();
                if (aux.get_data().size() > 0 && ((aux.get_data().size() & (aux.get_data().size() - 1)) != 0)) {
                    throw std::invalid_argument("magnetizing_current_data vector size from current is not a power of 2");
                }

            }
        }
    }

    MagnetizingInductanceOutput magnetizingInductanceOutput;
    currentInitialPermeability = initialPermeability.get_initial_permeability(core.resolve_material(), temperature, std::nullopt, frequency);
    magnetizingInductanceOutput = reluctanceModel->get_core_reluctance(core, currentInitialPermeability);
    // The gaps' reluctance does not depend on the permeability: every evaluation below reuses this one (its core and
    // ungapped reluctances are set again by each).
    const MagnetizingInductanceOutput gappingReluctanceOutput = magnetizingInductanceOutput;
    modifiedTotalReluctance = magnetizingInductanceOutput.get_core_reluctance();
    modifiedMagnetizingInductance = pow(numberTurnsPrimary, 2) / modifiedTotalReluctance;

    // ABT #1223: under DC bias the permeability is a fixed point mu = F(mu): the bias flux density
    // follows from the magnetizing current and the reluctance, both of which depend on mu, and the
    // bias field is read from that flux density on the material's magnetisation curve. The previous
    // code ran one pass and returned it as converged. Plain iteration is used until two evaluations
    // bracket the root (F overshooting), then bisection in log(mu); no convergence throws.
    // Set by the last evaluation below: the excitation is a line-cycle record (switching cycles riding on a line
    // swing) whose MMF the current imposes, so each switching cycle sees its own instantaneous line bias.
    bool lineCycleRecordUnderImposedMagnetomotiveForce = false;
    // The material resolved above, read in place by every evaluation (resolve_material() returned a copy per call).
    std::optional<CoreMaterial> resolvedMaterialStorage;
    auto biasedPermeability = [&](double permeability) -> double {
        lineCycleRecordUnderImposedMagnetomotiveForce = false;
        currentInitialPermeability = permeability;
        magnetizingInductanceOutput = reluctanceModel->get_core_reluctance(core, permeability, gappingReluctanceOutput);
        currentTotalReluctance = magnetizingInductanceOutput.get_core_reluctance();
        modifiedTotalReluctance = currentTotalReluctance;
        modifiedMagnetizingInductance = pow(numberTurnsPrimary, 2) / currentTotalReluctance;
        double nextPermeability = permeability;
        // Which quantity the excitation fixes decides how the DC operating point is found: a voltage
        // whose DC comes from its own volt-seconds fixes the flux (Faraday); everything else (a
        // current, or a DC set by the load currents) fixes the MMF.
        bool biasFluxImposed = false;
        // The peak field strength of a B read on the magnetisation curve (the unipolar DCM path below), for the
        // saturation check (DcBiasPoint::peakMagneticFieldStrength).
        std::optional<double> curvePeakFieldStrength;

        if (operatingPoint) {
            if (operatingPoint->get_mutable_excitations_per_winding().size() > 0) {
                // The primary excitation's frequency: the stamp below replaces the excitation with a copy that keeps it.
                const double excitationFrequency = operatingPoint->get_excitations_per_winding()[0].get_frequency();

                auto stamp = stamp_magnetizing_current(operatingPoint, core, coil, _topology, _requiredTurnsRatios, modifiedMagnetizingInductance, frequency);
                biasFluxImposed = stamp.biasFluxImposed;

                // The stamped magnetizing current, read once (the MAS getters return copies).
                SignalDescriptor stampedMagnetizingCurrent = operatingPoint->get_excitations_per_winding()[0].get_magnetizing_current().value();
                const Waveform& stampedMagnetizingCurrentWaveform = mas_access::waveform_ref(stampedMagnetizingCurrent).value();
                const auto& aux = stampedMagnetizingCurrentWaveform;
                if (aux.get_data().size() > 0 && ((aux.get_data().size() & (aux.get_data().size() - 1)) != 0)) {
                    throw std::invalid_argument("magnetizing_current_data vector size from voltage is not a power of 2 [size=" + std::to_string(aux.get_data().size()) + "]");
                }

                if (!mas_access::time_ref(stampedMagnetizingCurrentWaveform)) {
                    auto magnetizingCurrent = Inputs::standardize_waveform(stampedMagnetizingCurrent, excitationFrequency);
                    operatingPoint->get_mutable_excitations_per_winding()[0].set_magnetizing_current(magnetizingCurrent);
                    stampedMagnetizingCurrent = magnetizingCurrent;
                }

                auto magneticFlux = OpenMagnetics::MagneticField::calculate_magnetic_flux(std::move(stampedMagnetizingCurrent), currentTotalReluctance, numberTurnsPrimary, operatingPoint->get_mutable_excitations_per_winding()[0].get_frequency());
                auto magneticFluxDensity = OpenMagnetics::MagneticField::calculate_magnetic_flux_density(magneticFlux, effectiveArea);
                result.second = magneticFluxDensity;

                // A voltage fixes the flux swing by Faraday: N * A_e * dB = integral of v dt, whatever the
                // permeability (the magnetizing current scales with 1/L and the flux with L). A swing wider than
                // twice the saturation flux density fits no bias at all: the core saturates. That used to be refused
                // here (ABT #1740); since ABT #1855 the model gives its numbers for it (the flux density is what the
                // volt-seconds impose, the DC point is found below on the material's curve, which continues past
                // saturation on the vacuum slope) and ResultsAnalyzer::check_saturation reports the saturation.
                double switchingFrequency = Inputs::get_switching_frequency(operatingPoint->get_mutable_excitations_per_winding()[0]);

                // The bias is a flux density: the DC offset, or the largest harmonic below the
                // switching frequency (a line-frequency swing biases the core like DC). The field
                // strength at that DC point is found on the material's own magnetisation curve,
                // B(H) = mu0 * integral of mu_rev: by inverting it when the flux is imposed (ABT
                // #1093's inversion), or on the load line when the MMF is. Never as B / (mu0 * mu_rev):
                // mu_rev is the small-signal slope at the bias, not B/H, and dividing by it ran the
                // fixed point into a spurious saturated root (ABT #1223).
                // The DC is the time average of B, its zero-frequency harmonic (not the processed offset, the waveform's
                // midpoint); under a line-cycle record the bias is the peak of the record's envelope instead. One
                // definition, shared with the gap solve: calculate_bias_flux_density (ABT #2394). The stored waveform
                // may be compressed to its corners, whose trapezoid average is not exact, so it only gives the sign.
                const auto& fluxDensityWaveform = mas_access::waveform_ref(magneticFluxDensity).value();
                if (!mas_access::time_ref(fluxDensityWaveform) || fluxDensityWaveform.get_data().size() < 2) {
                    throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                        "Magnetizing inductance under DC bias: the flux density waveform needs a time axis and two points");
                }
                double bFieldDcBias = calculate_bias_flux_density(magneticFluxDensity, switchingFrequency);
                double fluxDensityDcMagnitude = mas_access::harmonics_ref(magneticFluxDensity).value().get_amplitudes()[0];
                double fluxDensityAverage = std::copysign(fluxDensityDcMagnitude, Inputs::calculate_waveform_average(fluxDensityWaveform));
                double hFieldDcBias;
                if (biasFluxImposed) {
                    hFieldDcBias = InitialPermeability::get_magnetic_field_dc_bias_for_flux_density(core.resolve_material_unstored(resolvedMaterialStorage), bFieldDcBias, temperature, frequency, false);
                }
                else {
                    // The flux above was computed linearly from the magnetizing current through this
                    // pass's reluctance, so bias flux x reluctance recovers the imposed bias MMF. The DC
                    // point is then the load line of that MMF against the gaps and the material curve.
                    double biasMagnetomotiveForce = bFieldDcBias * effectiveArea * currentTotalReluctance;
                    double ungappedCoreReluctance = magnetizingInductanceOutput.get_ungapped_core_reluctance().value();
                    double gapReluctance = currentTotalReluctance - ungappedCoreReluctance;
                    if (gapReluctance < 0) {
                        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                            "Magnetizing inductance under DC bias: the total reluctance " + std::to_string(currentTotalReluctance) +
                            " 1/H is below the ungapped core's " + std::to_string(ungappedCoreReluctance) + " 1/H");
                    }
                    double effectiveLength = core.get_processed_description()->get_effective_parameters().get_effective_length();
                    lineCycleRecordUnderImposedMagnetomotiveForce = switchingFrequency > frequency;

                    // ABT #1942: the small-signal superposition below (the DC point on the load line, the ripple
                    // linear about it at mu_rev) holds while the magnetizing current rides on its bias and never
                    // reaches zero: the core then swings a minor loop about the DC point (CCM, DC-biased chokes).
                    // A current that comes back to zero (or through it) every cycle, a DCM flyback or inductor, takes
                    // the core from 0 up its magnetisation curve and back each cycle: with ripple 2.5 times its
                    // average the superposition put B on a DC floor at the load line of the average MMF, above the
                    // curve's (an EL 25 Fair-Rite 78 inductor at 0 -> 5.73 A: 0.273 -> 0.537 T for the curve's
                    // 0 -> 0.439 T). There B is read on the curve sample by sample, as each line-cycle record's cycle
                    // reads its bias below: with the current imposed, B = B_LL(N i(t)) on the load line of the gaps;
                    // with the current from the voltage, B is Faraday's, anchored where the magnetizing current is
                    // zero (the dead time, Inputs::calculate_magnetizing_current_dc_anchor), and the magnetizing
                    // current is read back from the same load line, N i(t) = H(B) l_e + B A_e R_gap. Only a DC bias
                    // (no line-frequency swing, not a line-cycle record) takes this path; those keep theirs.
                    // Unipolar only (Alf, 2026-10-18): a current that goes on through zero to the other polarity
                    // (bipolar AC, a DC choke whose ripple crosses zero, a dead time that rings below zero) is not a
                    // core starting from zero each cycle, and keeps today's path (its own model is ABT #1959). How far
                    // past zero still counts as reaching it is the error the waveform's own construction can put there:
                    //  - a magnetizing current integrated from the voltage (Faraday, stamp.fromVoltage) is continuous,
                    //    and the trapezoid integration of a voltage edge that falls between two samples misplaces the
                    //    flux linkage by at most |dv| dt / 2 <= max|v| dt, so the dead-time anchor can sit up to one
                    //    sample's change of the current, max|i[k+1] - i[k]|, on the far side of zero (slow_simulation's
                    //    flyback: -0.020 A against a 9.07 A step and a 281 A peak);
                    //  - a current the circuit imposes is the given waveform's own samples, linear between its points, so
                    //    it cannot go below its lowest point: only rounding can, n * eps * |i|max on n samples. Its steps
                    //    are no measure here: a DCM inductor's current falls to zero in one sample (low_filling_inductor:
                    //    a 5.73 A step), and such a step would admit a reversal as deep as the peak.
                    // An excursion past that bound is resolved by the samples: it is a reversal.
                    bool dcBias = bFieldDcBias == fluxDensityDcMagnitude;
                    bool magnetizingCurrentReachesZero = false;
                    SignalDescriptor sampledMagnetizingCurrent;
                    if (dcBias && !lineCycleRecordUnderImposedMagnetomotiveForce) {
                        // On the magnetizing current's own samples (the core-loss split reads B and i_m over the same
                        // span), sampled first if it is stored as its corners only.
                        sampledMagnetizingCurrent = operatingPoint->get_mutable_excitations_per_winding()[0].get_magnetizing_current().value();
                        auto sampledCurrentWaveform = sampledMagnetizingCurrent.get_waveform().value();
                        if (!Inputs::is_waveform_sampled(sampledCurrentWaveform)) {
                            sampledCurrentWaveform = Inputs::calculate_sampled_waveform(sampledCurrentWaveform, frequency);
                        }
                        sampledMagnetizingCurrent.set_waveform(sampledCurrentWaveform);
                        double polarity = Inputs::calculate_waveform_average(sampledCurrentWaveform) < 0 ? -1.0 : 1.0;
                        const auto& currentData = sampledCurrentWaveform.get_data();
                        if (currentData.size() < 2) {
                            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                                "Magnetizing inductance under DC bias: the sampled magnetizing current needs two points, it has " +
                                std::to_string(currentData.size()));
                        }
                        double reversalTolerance = 0;
                        if (stamp.fromVoltage) {
                            for (size_t index = 0; index < currentData.size(); ++index) {
                                // The waveform is periodic: its last sample is followed by its first.
                                reversalTolerance = std::max(reversalTolerance, fabs(currentData[(index + 1) % currentData.size()] - currentData[index]));
                            }
                        }
                        else {
                            double largestMagnitude = 0;
                            for (auto current : currentData) {
                                largestMagnitude = std::max(largestMagnitude, fabs(current));
                            }
                            reversalTolerance = currentData.size() * std::numeric_limits<double>::epsilon() * largestMagnitude;
                        }
                        double lowestPolarisedCurrent = polarity * *std::min_element(currentData.begin(), currentData.end(),
                            [polarity](double a, double b) { return polarity * a < polarity * b; });
                        magnetizingCurrentReachesZero = lowestPolarisedCurrent <= 0 && lowestPolarisedCurrent >= -reversalTolerance;
                    }

                    // ABT #2502 (Alf, 2026-11-22): a current anchored on the winding current's peak takes the same path.
                    // Ampere gives the MMF at that instant, N Ipk, and the load line the flux density there; Faraday
                    // gives the swing below it, and the current is read back from the load line sample by sample.
                    // Converting the peak with the linear inductance put it above B_sat below the knee's collapse, and
                    // at 0.003 T once the solve reached mu = 1 (the whole swing below it, on a negative bias).
                    const bool peakAnchoredOnCurve = dcBias && !lineCycleRecordUnderImposedMagnetomotiveForce && stamp.fromVoltage &&
                                                     stamp.peakAnchorCurrent.has_value();
                    const bool fluxDensityReadOnCurve = magnetizingCurrentReachesZero || peakAnchoredOnCurve;
                    if (fluxDensityReadOnCurve) {
                        const auto& coreMaterial = core.resolve_material_unstored(resolvedMaterialStorage);
                        // The caller's share keeps the cached curve alive for every sample (ABT #838).
                        const auto magnetisationCurve = InitialPermeability::get_magnetisation_curve(coreMaterial, temperature, frequency);
                        if (peakAnchoredOnCurve) {
                            const double anchorCurrent = stamp.peakAnchorCurrent.value();
                            const double anchorFluxDensity = InitialPermeability::get_dc_operating_point_for_magnetomotive_force(
                                *magnetisationCurve, numberTurnsPrimary * fabs(anchorCurrent), effectiveLength, effectiveArea, gapReluctance).second;
                            auto anchoredWaveform = magneticFluxDensity.get_waveform().value();
                            auto& anchoredData = anchoredWaveform.get_mutable_data();
                            // The anchor is the flux linkage's maximum (calculate_magnetizing_current_dc_anchor).
                            double anchorShift = std::copysign(anchorFluxDensity, anchorCurrent) - *std::max_element(anchoredData.begin(), anchoredData.end());
                            // ABT #2573: when the volt-seconds swing the flux by more than B at that peak, the anchor puts
                            // the bottom of the swing below zero, a magnetizing current flowing backwards. Windings whose
                            // currents never reverse (a flyback with an output diode) cannot carry one: the magnetizing
                            // current reaches zero, by Ampere B is zero there, and Faraday gives the top, as in a dead
                            // time. The winding current's peak is then below the one these volt-seconds need. Windings
                            // whose currents do reverse (a synchronous or active-clamp flyback) keep the peak anchor.
                            const double lowestFluxDensity = *std::min_element(anchoredData.begin(), anchoredData.end());
                            if (anchorCurrent > 0 && lowestFluxDensity + anchorShift < 0 && !any_winding_current_reverses(*operatingPoint)) {
                                anchorShift = -lowestFluxDensity;
                            }
                            for (auto& datum : anchoredData) {
                                datum += anchorShift;
                            }
                            auto anchoredProcessed = Inputs::calculate_basic_processed_data(anchoredWaveform);
                            magneticFluxDensity.set_waveform(std::move(anchoredWaveform));
                            auto anchoredHarmonics = magneticFluxDensity.get_harmonics().value();
                            anchoredHarmonics.get_mutable_amplitudes()[0] = fabs(fluxDensityAverage + anchorShift);
                            magneticFluxDensity.set_harmonics(std::move(anchoredHarmonics));
                            magneticFluxDensity.set_processed(std::move(anchoredProcessed));
                            result.second = magneticFluxDensity;
                        }
                        if (stamp.fromVoltage) {
                            // Faraday's flux density (stored as its corners) on as many samples as the magnetizing current has.
                            auto fluxDensityWaveformSampled = Inputs::calculate_sampled_waveform(magneticFluxDensity.get_waveform().value(), frequency,
                                                                                                 sampledMagnetizingCurrent.get_waveform()->get_data().size());
                            Waveform currentWaveform;
                            currentWaveform.set_time(fluxDensityWaveformSampled.get_time());
                            std::vector<double> currentData;
                            double peakFieldStrength = 0;
                            for (auto fluxDensity : fluxDensityWaveformSampled.get_data()) {
                                auto [fieldStrength, magnetomotiveForce] = InitialPermeability::get_magnetomotive_force_for_flux_density(
                                    *magnetisationCurve, fabs(fluxDensity), effectiveLength, effectiveArea, gapReluctance);
                                peakFieldStrength = std::max(peakFieldStrength, fieldStrength);
                                currentData.push_back(std::copysign(magnetomotiveForce, fluxDensity) / numberTurnsPrimary);
                            }
                            curvePeakFieldStrength = peakFieldStrength;
                            currentWaveform.set_data(currentData);
                            SignalDescriptor magnetizingCurrent;
                            magnetizingCurrent.set_waveform(currentWaveform);
                            magnetizingCurrent.set_harmonics(Inputs::calculate_harmonics_data(currentWaveform, frequency));
                            magnetizingCurrent.set_processed(Inputs::calculate_processed_data(magnetizingCurrent, currentWaveform, false));
                            operatingPoint->get_mutable_excitations_per_winding()[0].set_magnetizing_current(magnetizingCurrent);
                            // The bias is the average MMF of that current.
                            biasMagnetomotiveForce = numberTurnsPrimary * fabs(Inputs::calculate_waveform_average(currentWaveform));
                        }
                        else {
                            auto currentWaveform = sampledMagnetizingCurrent.get_waveform().value();
                            std::vector<double> fluxDensityData;
                            double peakFieldStrength = 0;
                            for (auto current : currentWaveform.get_data()) {
                                double magnetomotiveForce = numberTurnsPrimary * current;
                                auto [fieldStrength, fluxDensity] = InitialPermeability::get_dc_operating_point_for_magnetomotive_force(
                                    *magnetisationCurve, fabs(magnetomotiveForce), effectiveLength, effectiveArea, gapReluctance);
                                peakFieldStrength = std::max(peakFieldStrength, fieldStrength);
                                fluxDensityData.push_back(std::copysign(fluxDensity, magnetomotiveForce));
                            }
                            curvePeakFieldStrength = peakFieldStrength;
                            Waveform curveFluxDensityWaveform;
                            curveFluxDensityWaveform.set_time(currentWaveform.get_time());
                            curveFluxDensityWaveform.set_data(fluxDensityData);
                            SignalDescriptor curveFluxDensity;
                            curveFluxDensity.set_waveform(curveFluxDensityWaveform);
                            curveFluxDensity.set_harmonics(Inputs::calculate_harmonics_data(curveFluxDensityWaveform, frequency));
                            curveFluxDensity.set_processed(Inputs::calculate_basic_processed_data(curveFluxDensityWaveform));
                            result.second = curveFluxDensity;
                        }
                    }

                    auto [loadLineFieldStrength, loadLineFluxDensity] = InitialPermeability::get_dc_operating_point_for_magnetomotive_force(
                        core.resolve_material_unstored(resolvedMaterialStorage), biasMagnetomotiveForce, effectiveLength, effectiveArea, gapReluctance, temperature, frequency);
                    hFieldDcBias = loadLineFieldStrength;

                    // The flux above is linear in mu_rev, the small-signal slope: right for the
                    // ripple, but its DC part is N*I_dc/(R(mu_rev)*A_e), which collapses towards zero
                    // once the bias drives mu_rev down (a saturated core reported 0.03 T). The DC flux
                    // density is the load line's B(H) on the magnetisation curve, so the offset is
                    // moved there. When the bias is a line-frequency swing rather than DC, the swing
                    // is left as computed.
                    if (!fluxDensityReadOnCurve && bFieldDcBias == fabs(fluxDensityAverage) && fluxDensityAverage != 0) {
                        double offsetShift = std::copysign(loadLineFluxDensity, fluxDensityAverage) - fluxDensityAverage;
                        auto shiftedWaveform = magneticFluxDensity.get_waveform().value();
                        for (auto& datum : shiftedWaveform.get_mutable_data()) {
                            datum += offsetShift;
                        }
                        // The processed data is computed from the shifted waveform before it is moved in.
                        auto shiftedProcessed = Inputs::calculate_basic_processed_data(shiftedWaveform);
                        magneticFluxDensity.set_waveform(std::move(shiftedWaveform));
                        auto shiftedHarmonics = magneticFluxDensity.get_harmonics().value();
                        shiftedHarmonics.get_mutable_amplitudes()[0] = loadLineFluxDensity;
                        magneticFluxDensity.set_harmonics(std::move(shiftedHarmonics));
                        magneticFluxDensity.set_processed(std::move(shiftedProcessed));
                        result.second = magneticFluxDensity;
                    }
                }

                // The model's value, not the checked one: a value at or below the vacuum's means the DC point
                // has left the material's curve, and the loop below takes the saturated material's 1.
                nextPermeability = initialPermeability.get_initial_permeability_model_value(core.resolve_material_unstored(resolvedMaterialStorage), temperature, hFieldDcBias, frequency);
                // The last evaluation is the converged one: the output above is built at its permeability.
                _lastDcBiasPoint = DcBiasPoint{hFieldDcBias, temperature, frequency, curvePeakFieldStrength};
            }
        }
        return nextPermeability;
    };

    const size_t maximumBiasEvaluations = 60;
    const double biasConvergenceTolerance = 1e-3;
    const double currentInitialPermeabilityUnbiased = currentInitialPermeability;
    double permeability = currentInitialPermeability;
    std::optional<double> permeabilityAboveRoot;   // F(mu) < mu
    std::optional<double> permeabilityBelowRoot;   // F(mu) > mu
    // F(mu) / mu - 1 at the two ends of the bracket, to tell a root from a jump of F when the bracket closes.
    double relativeResidualAboveRoot = 0;
    double relativeResidualBelowRoot = 0;
    // A bracket around a continuous root, closed to the tolerance in log(mu), leaves residuals of the order of
    // |dlog F / dlog mu - 1| times the tolerance at its ends; both ends this far from F = mu (100 times the
    // tolerance) mean the bracket closed on a jump of F, not on a root.
    const double jumpRelativeResidual = 100 * biasConvergenceTolerance;
    bool closedOnJump = false;
    bool biasConverged = false;
    for (size_t evaluation = 0; evaluation < maximumBiasEvaluations; ++evaluation) {
        double nextPermeability = biasedPermeability(permeability);
        if (!std::isfinite(nextPermeability)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Magnetizing inductance under DC bias: the material's biased permeability at mu = " +
                std::to_string(permeability) + " is not finite (" + std::to_string(nextPermeability) + ")");
        }
        // The DC point has reached the vacuum's permeability, or a model value below it (the amplitude
        // permeability and the 1/(a + b H^c) fits fall to 0 past the knee): the core material is saturated at
        // that bias, and its reversible permeability there is the vacuum's, 1: the slope the material's own
        // magnetisation curve takes past the knee (InitialPermeability::get_magnetisation_curve), and the
        // saturated state of the DC-bias sweep (ABT #1790). With the flux swing fixed by volt-seconds, a lower
        // permeability means more magnetizing current and so more bias, and the iteration ran away to
        // H = 3.6e17 A/m and mu = 8e-13 on the model value (ABT #1740); at 1 it has its fixed point. Until
        // ABT #1855 this was refused (SaturationException); the model now gives its numbers for the saturated
        // core and ResultsAnalyzer::check_saturation reports the saturation. A material whose own permeability
        // is the vacuum's is left alone.
        if (nextPermeability <= 1 && currentInitialPermeabilityUnbiased > 1) {
            nextPermeability = 1;
        }
        double residual = nextPermeability - permeability;
        if (fabs(residual) <= biasConvergenceTolerance * permeability) {
            biasConverged = true;
            break;
        }
        if (residual < 0) {
            permeabilityAboveRoot = permeability;
            relativeResidualAboveRoot = residual / permeability;
        }
        else {
            permeabilityBelowRoot = permeability;
            relativeResidualBelowRoot = residual / permeability;
        }
        if (permeabilityAboveRoot && permeabilityBelowRoot) {
            if (fabs(log(permeabilityAboveRoot.value() / permeabilityBelowRoot.value())) <= biasConvergenceTolerance) {
                biasConverged = true;
                closedOnJump = fabs(relativeResidualAboveRoot) > jumpRelativeResidual && fabs(relativeResidualBelowRoot) > jumpRelativeResidual;
                break;
            }
            permeability = sqrt(permeabilityAboveRoot.value() * permeabilityBelowRoot.value());
        }
        else {
            permeability = nextPermeability;
        }
    }
    if (!biasConverged) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Magnetizing inductance did not converge under DC bias in " + std::to_string(maximumBiasEvaluations) +
            " evaluations (last permeability " + std::to_string(permeability) + ")");
    }

    // The saturated state (mu = 1) is a fixed point whenever the bias it implies stays past the knee, but it can
    // coexist with an unsaturated one: the bias MMF grows as mu falls (the magnetizing current of a lower inductance
    // swings wider), and a material whose DC-bias table ends in a step to the saturated mu = 1 has two fixed points
    // on either side of that step. Plain iteration from the unbiased permeability can step past the knee in one
    // move and land on mu = 1 although a root inside the material's data exists (a flyback on DMR96 at 12 -> 14 A,
    // 100 kHz: 647 A/m after the first step, then mu = 1 at 5885 A/m, while mu = 51.7 at 449 A/m, inside the
    // table, is a fixed point too). The physical operating point is the unsaturated root the bias reaches from the
    // unbiased state, the highest one below it. It is searched for between mu = 1 and the lowest permeability
    // known to lie above the root, downwards in factors of 2; a sign change there is bisected, and accepted only
    // if it is a root (F(mu) = mu within the tolerance), not the step itself. Without one the saturated core is
    // the answer.
    if (permeability <= 1 && currentInitialPermeabilityUnbiased > 1 && permeabilityAboveRoot && permeabilityAboveRoot.value() > 1) {
        size_t evaluations = 0;
        auto residualAt = [&](double candidate) {
            if (++evaluations > maximumBiasEvaluations) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Magnetizing inductance under DC bias: the search for an unsaturated operating point did not converge in " +
                    std::to_string(maximumBiasEvaluations) + " evaluations");
            }
            double next = biasedPermeability(candidate);
            if (!std::isfinite(next)) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Magnetizing inductance under DC bias: the material's biased permeability at mu = " +
                    std::to_string(candidate) + " is not finite (" + std::to_string(next) + ")");
            }
            return std::max(next, 1.0) - candidate;
        };
        double upper = permeabilityAboveRoot.value();   // F(upper) < upper
        std::optional<double> unsaturatedRoot;
        for (double candidate = upper / 2; candidate > 1 && !unsaturatedRoot; candidate /= 2) {
            double residual = residualAt(candidate);
            if (fabs(residual) <= biasConvergenceTolerance * candidate) {
                unsaturatedRoot = candidate;
                break;
            }
            if (residual < 0) {
                upper = candidate;
                continue;
            }
            // F(candidate) > candidate, F(upper) < upper: bisect in log(mu).
            double lower = candidate;
            while (fabs(log(upper / lower)) > biasConvergenceTolerance) {
                double middle = sqrt(upper * lower);
                double middleResidual = residualAt(middle);
                if (fabs(middleResidual) <= biasConvergenceTolerance * middle) {
                    unsaturatedRoot = middle;
                    break;
                }
                if (middleResidual < 0) {
                    upper = middle;
                }
                else {
                    lower = middle;
                }
            }
            // The bracket closed on a jump of F, not on a root: no unsaturated fixed point lies here or below
            // it in this bracket. The search ends; the saturated core stays the answer.
            break;
        }
        // The output (inductance, flux density, DC point) is that of the last evaluation: make it the answer's.
        permeability = unsaturatedRoot ? unsaturatedRoot.value() : 1.0;
        biasedPermeability(permeability);
    }

    // The bracket closed on a jump of F, not on a root: F(mu) > mu just below it and F(mu) < mu just above it,
    // with no fixed point between (the step of a DC-bias table that ends where the material is taken as saturated:
    // DMR96 on a flyback at 12 -> 14 A and 200 kHz, F = 50 just below mu = 26.1 and F = 1 just above it, and
    // F(1) = 59.9, so the saturated mu = 1 is no fixed point either). The bias holds the core at the edge of its
    // data, where the next increment of bias leaves it: no unsaturated operating point exists, and the core is
    // taken as saturated, mu_r = 1. The output is built at it. The bias at mu_r = 1 can lie inside the table (F(1)
    // = 59.9 above), where no criterion on the DC point sees the saturation, so the DC point carries the mark that
    // no operating point exists, and ResultsAnalyzer::check_saturation flags the point on it.
    if (closedOnJump && currentInitialPermeabilityUnbiased > 1) {
        permeability = 1.0;
        biasedPermeability(permeability);
        if (!_lastDcBiasPoint) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Magnetizing inductance under DC bias: the DC solve found no operating point, but the evaluation at mu_r = 1 recorded no DC bias point");
        }
        _lastDcBiasPoint->noDcOperatingPoint = true;
    }

    // A line-cycle record under an imposed MMF (a DMC or PFC choke carrying its line current with the switching
    // ripple): the permeability above is the one at the line swing's peak, the operating point that sets the
    // inductance the circuit can count on. The flux density each switching cycle actually swings is not: the
    // line bias changes over the line cycle, and a cycle near the zero crossing sees the unbiased, larger
    // permeability (ABT #1764: on the web DMC wizard's T 48/23/19 MPP 300 toroid the peak permeability, ~104,
    // for every cycle priced the ripple at 1.74 W against ~6.8 W with each cycle at its own bias). Each cycle,
    // bounded by the valleys of the magnetizing current, keeps the line flux density computed above (its mean),
    // and its ripple swings about it with the incremental permeability at the cycle's own line bias: the field
    // of its mean MMF on the same load line as the bias above.
    // ABT #1786: the cycle's line flux density is that load line's B on the material's magnetisation curve, as the
    // DC case reads its bias (Alf, 2026-10-18), not N i / (R(mu_peak) A_e): the curve's B(H) = mu0 * integral of
    // mu_rev lies well above mu0 mu_rev(H) H at the line peak (the web DMC fixture's T 48/23/19 MPP 300 at 2381 A/m:
    // 0.354 T linear). A line MMF past the load line at the curve's end (1000 times H_sat) has no B on the curve: it
    // throws, as the inverse does (ABT #1942). The peak field strength, the load line's H at the record's largest
    // MMF, goes to the saturation check against H_sat with the DC point (DcBiasPoint::peakMagneticFieldStrength).
    if (lineCycleRecordUnderImposedMagnetomotiveForce) {
        // The flux density is built on the magnetizing current's own samples: the core-loss split reads the two
        // records over the same span.
        // Read in place: nothing below writes the operating point's magnetizing current.
        const auto& magnetizingCurrentWaveform = mas_access::waveform_ref(mas_access::magnetizing_current_ref(operatingPoint->get_excitations_per_winding()[0]).value()).value();
        if (!mas_access::time_ref(magnetizingCurrentWaveform)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Magnetizing inductance of a line-cycle record: the magnetizing current has no time axis");
        }
        const auto& time = mas_access::time_ref(magnetizingCurrentWaveform).value();
        const auto& current = magnetizingCurrentWaveform.get_data();
        // The cycles are those of the magnetizing current. A model branch that drives the core with one switching
        // period instead of the record (the CMC branch's triangle of the line swing, for a caller that does not
        // name the topology) has no line cycle to bias its cycles with: its flux density stays as computed above.
        auto valleys = Inputs::find_switching_cycle_valleys(time, current);
        if (valleys) {
            // One switching period per cycle, as the core-loss split reads them (Inputs::regularize_switching_cycle_valleys,
            // ABT #2522, Alf 2026-11-27).
            valleys = Inputs::regularize_switching_cycle_valleys(time, current, valleys.value());
            auto coreMaterial = core.resolve_material();
            // The material's magnetisation curve, fetched once for the record: every cycle's load line is read on it.
            // (shared with the bounded cache, ABT #838: this share keeps the curve alive for every cycle.)
            const auto magnetisationCurve = InitialPermeability::get_magnetisation_curve(coreMaterial, temperature, frequency);
            double effectiveLength = core.get_processed_description()->get_effective_parameters().get_effective_length();
            double ungappedCoreReluctance = magnetizingInductanceOutput.get_ungapped_core_reluctance().value();
            double gapReluctance = currentTotalReluctance - ungappedCoreReluctance;
            // The cycles' bounds: before the first valley the first cycle continues, after the last one the last.
            std::vector<size_t> bounds = valleys.value();
            bounds.front() = 0;
            bounds.back() = current.size();
            // The line load line, read on the curve. Past the curve's end it throws, unless
            // Settings::allowCorePastMagnetisationCurve lets the core be taken as fully saturated there (never under an
            // adviser; Alf, 2026-11-20): the crossing then continues on the vacuum's slope, with a WARNING.
            double curveEndFieldStrength = magnetisationCurve->fieldStrength.back();
            double curveEndFluxDensity = magnetisationCurve->fluxDensity.back();
            double curveEndMagnetomotiveForce = curveEndFieldStrength * effectiveLength + curveEndFluxDensity * effectiveArea * gapReluctance;
            auto lineLoadLine = [&](double magnetomotiveForce) {
                if (fabs(magnetomotiveForce) > curveEndMagnetomotiveForce &&
                    !core_past_magnetisation_curve_allowed(
                        "Material " + magnetisationCurve->materialName + ": its magnetisation curve ends at " +
                            format_significant(curveEndFluxDensity) + " T, at " + format_quantity(curveEndFieldStrength, "A/m") +
                            " (1000 times its saturation field strength); past it the core is taken as fully saturated, its flux "
                            "density growing as in vacuum",
                        {MaterialDataAskedQuantity::MAGNETIC_FLUX_DENSITY_AMPLITUDE, curveEndFluxDensity, "the line-cycle MMF of " +
                            format_significant(fabs(magnetomotiveForce)) + " A-turns lies past the load line at the curve's end"})) {
                    throw SaturationException(
                        "The line-cycle MMF " + std::to_string(fabs(magnetomotiveForce)) + " A-turns on material " + magnetisationCurve->materialName +
                        " lies past the load line at the end of its magnetisation curve, " + std::to_string(curveEndMagnetomotiveForce) +
                        " A-turns (" + std::to_string(curveEndFluxDensity) + " T at " + std::to_string(curveEndFieldStrength) +
                        " A/m, 1000 times its saturation field strength): the core is driven far past saturation, and its curve has no flux density for that MMF");
                }
                return InitialPermeability::get_dc_operating_point_for_magnetomotive_force(
                    *magnetisationCurve, fabs(magnetomotiveForce), effectiveLength, effectiveArea, gapReluctance);
            };
            double largestCurrentMagnitude = 0;
            for (auto sample : current) {
                largestCurrentMagnitude = std::max(largestCurrentMagnitude, fabs(sample));
            }
            double peakFieldStrength = lineLoadLine(numberTurnsPrimary * largestCurrentMagnitude).first;
            std::vector<double> fluxDensityData(current.size());
            for (size_t cycleIndex = 0; cycleIndex + 1 < bounds.size(); ++cycleIndex) {
                size_t first = bounds[cycleIndex];
                size_t end = bounds[cycleIndex + 1];
                // The cycle's time average (trapezoids over its samples; the last cycle ends at the record's last one).
                size_t last = std::min(end, current.size() - 1);
                double cycleCurrent;
                if (time[last] > time[first]) {
                    double integral = 0;
                    for (size_t sampleIndex = first; sampleIndex < last; ++sampleIndex) {
                        integral += 0.5 * (current[sampleIndex] + current[sampleIndex + 1]) * (time[sampleIndex + 1] - time[sampleIndex]);
                    }
                    cycleCurrent = integral / (time[last] - time[first]);
                }
                else {
                    cycleCurrent = current[first];
                }
                double lineMagnetomotiveForce = numberTurnsPrimary * cycleCurrent;
                auto [lineFieldStrength, lineFluxDensity] = lineLoadLine(lineMagnetomotiveForce);
                double incrementalPermeability = initialPermeability.get_initial_permeability(coreMaterial, temperature, lineFieldStrength, frequency);
                double incrementalReluctance = reluctanceModel->get_ungapped_core_reluctance(core, incrementalPermeability) + gapReluctance;
                double cycleFluxDensity = std::copysign(lineFluxDensity, lineMagnetomotiveForce);
                for (size_t sampleIndex = first; sampleIndex < end; ++sampleIndex) {
                    fluxDensityData[sampleIndex] = cycleFluxDensity +
                        numberTurnsPrimary * (current[sampleIndex] - cycleCurrent) / (incrementalReluctance * effectiveArea);
                }
            }
            Waveform fluxDensityWaveform;
            fluxDensityWaveform.set_time(time);
            fluxDensityWaveform.set_data(std::move(fluxDensityData));
            SignalDescriptor magneticFluxDensity;
            bool skipHarmonics = false;
            std::optional<LineCycleHarmonicsSignature> harmonicsSignature;
            if (harmonicsDeferrable) {
                harmonicsSignature = LineCycleHarmonicsSignature{time, fluxDensityWaveform.get_data().size(), frequency, settings.get_inputs_trim_harmonics(),
                                                                 settings.get_winding_losses_harmonic_tolerance(), settings.get_inputs_number_points_sampled_waveforms()};
                const auto& samples = fluxDensityWaveform.get_data();
                skipHarmonics = lineCycleHarmonicsDeferral.computedOn && lineCycleHarmonicsDeferral.computedOn.value() == harmonicsSignature.value() &&
                                std::all_of(samples.begin(), samples.end(), [](double sample) { return std::isfinite(sample); });
            }
            if (skipHarmonics) {
                lineCycleHarmonicsDeferral.lastSkipped = true;
                lineCycleHarmonicsDeferral.lastFrequency = frequency;
            }
            else {
                magneticFluxDensity.set_harmonics(Inputs::calculate_harmonics_data(fluxDensityWaveform, frequency));
                if (harmonicsSignature) {
                    lineCycleHarmonicsDeferral.computedOn = std::move(harmonicsSignature);
                }
            }
            magneticFluxDensity.set_processed(Inputs::calculate_basic_processed_data(fluxDensityWaveform));
            magneticFluxDensity.set_waveform(std::move(fluxDensityWaveform));
            result.second = std::move(magneticFluxDensity);
            if (!_lastDcBiasPoint) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Magnetizing inductance of a line-cycle record: the DC-bias fixed point left no DC point to carry the peak field strength");
            }
            _lastDcBiasPoint->peakMagneticFieldStrength = peakFieldStrength;
        }
    }

    // Multi-column winding placement: the lumped N²/R model assumes the primary links
    // the main-column flux. When any winding is placed on another column, rebuild the
    // driving-point magnetizing inductance of the primary from the per-column
    // reluctance network at the converged permeability.
    {
        Magnetic magneticForPlacement;
        magneticForPlacement.set_core(core);
        magneticForPlacement.set_coil(coil);
        if (ReluctanceNetwork::has_non_main_placement(magneticForPlacement)) {
            ReluctanceNetwork magneticCircuit(core, magnetizingInductanceOutput.get_ungapped_core_reluctance().value(),
                                            magnetizingInductanceOutput.get_reluctance_per_gap().value_or(std::vector<AirGapReluctanceOutput>{}));
            auto inductanceMatrix = magneticCircuit.calculate_magnetizing_inductance_matrix(magneticForPlacement);
            modifiedMagnetizingInductance = inductanceMatrix[0][0];

            // Per-column flux density: the driven column carries the full
            // driving-point flux through ITS area. The lumped B = Φ/Ae both uses the
            // wrong reluctance for a lateral-driven leg and averages over the
            // effective area; saturation is checked in the actual column.
            if (operatingPoint && operatingPoint->get_mutable_excitations_per_winding().size() > 0 &&
                mas_access::magnetizing_current_ref(operatingPoint->get_excitations_per_winding()[0])) {
                auto columnIndexPerWinding = ReluctanceNetwork::resolve_winding_column_indexes(magneticForPlacement);
                double drivenColumnArea = core.get_columns()[columnIndexPerWinding[0]].get_area();
                double drivingPointReluctance = pow(numberTurnsPrimary, 2) / modifiedMagnetizingInductance;
                auto magneticFlux = OpenMagnetics::MagneticField::calculate_magnetic_flux(
                    operatingPoint->get_mutable_excitations_per_winding()[0].get_magnetizing_current().value(),
                    drivingPointReluctance, numberTurnsPrimary, operatingPoint->get_mutable_excitations_per_winding()[0].get_frequency());
                result.second = OpenMagnetics::MagneticField::calculate_magnetic_flux_density(magneticFlux, drivenColumnArea);
                if (harmonicsDeferrable) {
                    lineCycleHarmonicsDeferral.lastSkipped = false;
                }
            }
        }
    }

    if (operatingPoint) {
        if (operatingPoint->get_mutable_excitations_per_winding().size() > 0) {
            // The primary excitation is copied only when its induced voltage has to be computed.
            if (!mas_access::voltage_ref(operatingPoint->get_excitations_per_winding()[0])) {
                OperatingPointExcitation excitation = Inputs::get_primary_excitation(*operatingPoint);
                operatingPoint->get_mutable_excitations_per_winding()[0].set_voltage(Inputs::calculate_induced_voltage(excitation, modifiedMagnetizingInductance));
            }
        }
    }

    auto& settings = Settings::GetInstance();
    if (settings.get_magnetizing_inductance_include_air_inductance()) {
        modifiedMagnetizingInductance += calculate_air_inductance(numberTurnsPrimary, core);
    }

    DimensionWithTolerance magnetizingInductanceWithTolerance;
    magnetizingInductanceWithTolerance.set_nominal(modifiedMagnetizingInductance);
    magnetizingInductanceOutput.set_magnetizing_inductance(magnetizingInductanceWithTolerance);

    result.first = magnetizingInductanceOutput;
    return result;
}

double MagnetizingInductance::calculate_inductance_air_solenoid(Magnetic magnetic) {
    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    return calculate_inductance_air_solenoid(core, coil);
}


double MagnetizingInductance::calculate_inductance_air_solenoid(Core core, Coil coil) {
    double numberTurnsPrimary = coil.get_functional_description()[0].get_number_turns();

    ReluctanceModels reluctanceModelEnum;
    from_json(_models["gapReluctance"], reluctanceModelEnum);
    auto reluctanceModel = OpenMagnetics::ReluctanceModel::factory(reluctanceModelEnum);
    double airCoreReluctance = reluctanceModel->get_air_cored_reluctance(coil.resolve_bobbin());
    auto modifiedMagnetizingInductance = pow(numberTurnsPrimary, 2) / airCoreReluctance;
    return modifiedMagnetizingInductance;
}

MagnetizingInductanceOutput MagnetizingInductance::calculate_inductance_from_number_turns_and_gapping(Core core, Coil coil, OperatingPoint* operatingPoint) {
    auto inductance_and_magnetic_flux_density = calculate_inductance_and_magnetic_flux_density(core, coil, operatingPoint);

    return inductance_and_magnetic_flux_density.first;
}

MagnetizingInductanceOutput MagnetizingInductance::calculate_inductance_from_number_turns_and_gapping(Magnetic magnetic, OperatingPoint* operatingPoint) {
    auto inductance_and_magnetic_flux_density = calculate_inductance_and_magnetic_flux_density(magnetic, operatingPoint);

    return inductance_and_magnetic_flux_density.first;
}

// The operating point the turns solve sizes against: a current-only excitation drives the core
// with its current as the magnetizing current. Returns the point's ambient temperature, the
// temperature the solve evaluates the material at.
static double prepare_sizing_operating_point(OperatingPoint& operatingPoint) {
    OperatingPointExcitation excitation = Inputs::get_primary_excitation(operatingPoint);
    if (!excitation.get_magnetizing_current() && !excitation.get_voltage()) {
        Inputs::set_current_as_magnetizing_current(&operatingPoint);
    }
    return operatingPoint.get_conditions().get_ambient_temperature();
}

// The saturation verdict the turns solve refuses on (ABT #1855): either criterion of
// ResultsAnalyzer::check_saturation at margin 1, with the DC point of the converged magnetizing model.
static SaturationVerdict sizing_saturation_verdict(Core& core, const SignalDescriptor& fluxDensity, double temperature,
                                                   std::optional<DcBiasPoint> dcBiasPoint) {
    return ResultsAnalyzer::check_saturation(core.resolve_material(), ResultsAnalyzer::get_peak_flux_density(fluxDensity),
                                             temperature, 1.0, dcBiasPoint);
}

// What a turns-for-inductance solve that refused for saturation can tell the user to change (ABT #2739).
// The generic remedy of ResultsAnalyzer::check_saturation (add turns, add or widen the gap, ...) is wrong
// here: more turns only raise the inductance and the flux density the solve is sizing for, and a toroid
// has no gap to add. The advice follows the core's shape family, never the text of a message.
static std::string sizing_saturation_remedy(const Core& core) {
    if (core.get_shape_family() == CoreShapeFamily::T) {
        return "Choose a larger core, a lower-permeability material (a powder or distributed-gap material), or lower the "
               "volt-seconds or the current";
    }
    return "Add or widen the gap, choose a larger core, or lower the volt-seconds";
}

static std::string sizing_saturation_message(const Core& core, const std::string& messageWithoutRemedy) {
    return messageWithoutRemedy + " The results of this operating point are those of a saturated core. " + sizing_saturation_remedy(core);
}

std::pair<bool, std::string> MagnetizingInductance::check_sizing_saturation(Core core, Coil coil, int64_t numberTurns, Inputs* inputs,
                                                                           std::string* messageWithoutRemedy) {
    RequiredTurnsRatiosScope requiredTurnsRatiosScope(*this, *inputs);
    if (inputs->get_operating_points().empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
                                    "check_sizing_saturation: the inputs have no operating point, so there is no flux to check on core '" +
                                    core.get_name().value_or("unnamed") + "'");
    }
    if (coil.get_functional_description().empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
                                    "check_sizing_saturation: the coil has no winding to put " + std::to_string(numberTurns) +
                                    " turns on, core '" + core.get_name().value_or("unnamed") + "'");
    }
    coil.get_mutable_functional_description()[0].set_number_turns(numberTurns);
    // Every operating point, as the inductance and saturation filters check every point.
    const size_t numberOperatingPoints = inputs->get_operating_points().size();
    for (size_t operatingPointIndex = 0; operatingPointIndex < numberOperatingPoints; ++operatingPointIndex) {
        OperatingPoint operatingPoint = inputs->get_operating_point(operatingPointIndex);
        double temperature = prepare_sizing_operating_point(operatingPoint);
        auto [inductanceOutput, fluxDensity] = calculate_inductance_and_magnetic_flux_density(core, coil, &operatingPoint);
        const auto verdict = sizing_saturation_verdict(core, fluxDensity, temperature, get_last_dc_bias_point());
        if (verdict.saturates) {
            std::string where = numberOperatingPoints > 1 ? "at operating point " + std::to_string(operatingPointIndex) + ": " : "";
            if (messageWithoutRemedy != nullptr) {
                *messageWithoutRemedy = where + verdict.messageWithoutRemedy;
            }
            return {true, where + verdict.message};
        }
    }
    return {false, ""};
}

int MagnetizingInductance::calculate_number_turns_from_gapping_and_inductance(Core core, Coil coil, Inputs* inputs, DimensionalValues preferredValue) {
    return solve_number_turns_from_gapping_and_inductance(std::move(core), std::move(coil), inputs, preferredValue, false);
}

int MagnetizingInductance::calculate_number_turns_from_gapping_and_inductance(Core core, Coil coil, Inputs* inputs, TurnsTarget target) {
    // The bound the target names must be in the requirement: resolve_dimensional_values would answer a
    // missing bound with another one, which is the DimensionalValues solve, not this one.
    const auto requirement = inputs->get_design_requirements().get_magnetizing_inductance();
    std::optional<double> bound;
    std::string boundName;
    DimensionalValues preferredValue;
    switch (target) {
        case TurnsTarget::AT_LEAST_MINIMUM:
            boundName = "minimum";
            preferredValue = DimensionalValues::MINIMUM;
            bound = requirement.get_minimum();
            break;
        case TurnsTarget::NEAREST_NOMINAL:
            boundName = "nominal";
            preferredValue = DimensionalValues::NOMINAL;
            bound = requirement.get_nominal();
            break;
        case TurnsTarget::AT_MOST_MAXIMUM:
            boundName = "maximum";
            preferredValue = DimensionalValues::MAXIMUM;
            bound = requirement.get_maximum();
            break;
        default:
            throw InvalidInputException(ErrorCode::INVALID_ARGUMENT, "calculate_number_turns_from_gapping_and_inductance: unknown TurnsTarget " +
                                        std::to_string(static_cast<int>(target)));
    }
    if (!bound) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "calculate_number_turns_from_gapping_and_inductance: the magnetizing inductance requirement has no " +
                                    boundName + " for core '" + core.get_name().value_or("unnamed") + "'");
    }
    if (!(bound.value() > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_ARGUMENT, "calculate_number_turns_from_gapping_and_inductance: the magnetizing inductance requirement's " +
                                    boundName + " is " + std::to_string(bound.value()) + " H, not a positive inductance, for core '" +
                                    core.get_name().value_or("unnamed") + "'");
    }
    if (coil.get_functional_description().empty()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "calculate_number_turns_from_gapping_and_inductance: the coil has no winding to solve the turns of, core '" +
                                    core.get_name().value_or("unnamed") + "'");
    }
    return solve_number_turns_from_gapping_and_inductance(std::move(core), std::move(coil), inputs, preferredValue,
                                                          target == TurnsTarget::AT_LEAST_MINIMUM);
}

TurnsForTargets MagnetizingInductance::calculate_number_turns_for_targets(Core core, Coil coil, Inputs* inputs) {
    const auto requirement = inputs->get_design_requirements().get_magnetizing_inductance();
    TurnsForTargets turns;
    if (requirement.get_minimum()) {
        turns.atLeastMinimum = calculate_number_turns_from_gapping_and_inductance(core, coil, inputs, TurnsTarget::AT_LEAST_MINIMUM);
    }
    if (requirement.get_nominal()) {
        turns.nearestNominal = calculate_number_turns_from_gapping_and_inductance(core, coil, inputs, TurnsTarget::NEAREST_NOMINAL);
    }
    if (requirement.get_maximum()) {
        turns.atMostMaximum = calculate_number_turns_from_gapping_and_inductance(core, coil, inputs, TurnsTarget::AT_MOST_MAXIMUM);
    }
    return turns;
}

int MagnetizingInductance::solve_number_turns_from_gapping_and_inductance(Core core, Coil coil, Inputs* inputs, DimensionalValues preferredValue,
                                                                         bool fewestTurnsAtMinimum) {
    RequiredTurnsRatiosScope requiredTurnsRatiosScope(*this, *inputs);
    const size_t numberOperatingPoints = inputs->get_operating_points().size();
    double desiredMagnetizingInductance = resolve_dimensional_values(
        inputs->get_design_requirements().get_magnetizing_inductance(), preferredValue);
    if (numberOperatingPoints <= 1 || desiredMagnetizingInductance <= 0 || coil.get_functional_description().empty()) {
        return calculate_number_turns_at_operating_point(core, coil, inputs, 0, preferredValue, fewestTurnsAtMinimum);
    }

    // The inductance filter checks the requirement at EVERY operating point, each with its own DC bias
    // (MagneticFilterMagnetizingInductance::evaluate_magnetic), so solving at the first point alone
    // sized a design that fails at a more biased one: a powder core sized at a light-load point has
    // too few turns at full load, where its permeability has rolled off (Alf, "Max N over points").
    std::vector<int> perPointTurns;
    std::optional<SaturationException> refusal;
    int64_t refusedTurns = 0;
    for (size_t operatingPointIndex = 0; operatingPointIndex < numberOperatingPoints; ++operatingPointIndex) {
        try {
            perPointTurns.push_back(calculate_number_turns_at_operating_point(core, coil, inputs, operatingPointIndex, preferredValue,
                                                                              fewestTurnsAtMinimum));
        }
        catch (const SaturationException& e) {
            if (!e.number_turns()) {
                throw;
            }
            // The refused count is still the turns this point needs; the combined refusal carries the
            // largest of them so a caller that re-gaps (ABT #1875) starts from enough turns for every point.
            refusedTurns = std::max(refusedTurns, e.number_turns().value());
            if (!refusal) {
                refusal.emplace(std::string("at operating point ") + std::to_string(operatingPointIndex) + ": " + e.what(),
                                e.number_turns().value());
            }
        }
    }
    if (refusal) {
        for (auto turns : perPointTurns) {
            refusedTurns = std::max<int64_t>(refusedTurns, turns);
        }
        throw SaturationException(refusal->what(), refusedTurns);
    }

    auto inductanceAtPoint = [&](int numberTurns, size_t operatingPointIndex) -> double {
        OperatingPoint operatingPoint = inputs->get_operating_point(operatingPointIndex);
        prepare_sizing_operating_point(operatingPoint);
        coil.get_mutable_functional_description()[0].set_number_turns(static_cast<int64_t>(numberTurns));
        auto out = calculate_inductance_from_number_turns_and_gapping(core, coil, &operatingPoint);
        return resolve_dimensional_values(out.get_magnetizing_inductance());
    };

    const int fewestTurns = *std::min_element(perPointTurns.begin(), perPointTurns.end());
    const int mostTurns = *std::max_element(perPointTurns.begin(), perPointTurns.end());
    int numberTurns;
    if (preferredValue == DimensionalValues::MINIMUM) {
        // A floor: the most any point needs (Alf: "solve per operating point and take the largest N").
        // With fewestTurnsAtMinimum each point's answer is the fewest turns clearing the floor there, so
        // this is the fewest clearing it at every point.
        numberTurns = mostTurns;
    }
    else if (preferredValue == DimensionalValues::MAXIMUM) {
        // A ceiling: the LARGEST N that keeps L <= max at every point, throwing if not even one turn
        // does (Alf, 2026-11-02: "Step down + largest N"). Each per-point answer is the largest count
        // at or below the ceiling at its own point, so the fewest of them is the answer; the step-down
        // below re-verifies it at every point.
        auto exceedsCeilingAt = [&](int candidate) -> std::optional<size_t> {
            for (size_t operatingPointIndex = 0; operatingPointIndex < numberOperatingPoints; ++operatingPointIndex) {
                if (inductanceAtPoint(candidate, operatingPointIndex) > desiredMagnetizingInductance) {
                    return operatingPointIndex;
                }
            }
            return std::nullopt;
        };
        numberTurns = fewestTurns;
        std::optional<size_t> violatingPoint = exceedsCeilingAt(numberTurns);
        while (violatingPoint && numberTurns > 1) {
            --numberTurns;
            violatingPoint = exceedsCeilingAt(numberTurns);
        }
        if (violatingPoint) {
            std::ostringstream reason;
            reason << "core '" << core.get_name().value_or("unnamed") << "' cannot keep the magnetizing inductance at or below "
                   << desiredMagnetizingInductance * 1e6 << " uH at every operating point: even " << numberTurns
                   << " turn exceeds it at operating point " << violatingPoint.value() << " ("
                   << inductanceAtPoint(numberTurns, violatingPoint.value()) * 1e6 << " uH)";
            throw CalculationException(ErrorCode::CALCULATION_DIVERGED, reason.str());
        }
    }
    else {
        // A nominal target is not a floor: no integer turn count hits it at every point, so take the
        // count whose worst deviation over the points is smallest (Alf: "the N whose worst-point
        // inductance error is smallest"). Every point's error grows away from its own answer, so the
        // best count lies between the fewest and the most turns any point asks for: scan that range.
        double bestWorstError = std::numeric_limits<double>::infinity();
        numberTurns = fewestTurns;
        for (int candidate = fewestTurns; candidate <= mostTurns; ++candidate) {
            double worstError = 0;
            for (size_t operatingPointIndex = 0; operatingPointIndex < numberOperatingPoints; ++operatingPointIndex) {
                worstError = std::max(worstError, std::abs(inductanceAtPoint(candidate, operatingPointIndex) - desiredMagnetizingInductance));
            }
            if (worstError < bestWorstError) {
                bestWorstError = worstError;
                numberTurns = candidate;
            }
        }
    }

    // The combined count was verified only at the point that chose it: check it at every point.
    std::string saturationMessageWithoutRemedy;
    auto [saturates, saturationMessage] = check_sizing_saturation(core, coil, numberTurns, inputs, &saturationMessageWithoutRemedy);
    if (saturates) {
        saturationMessage = sizing_saturation_message(core, saturationMessageWithoutRemedy);
        throw SaturationException("core '" + core.get_name().value_or("unnamed") + "' cannot reach the magnetizing inductance of " +
                                  std::to_string(desiredMagnetizingInductance * 1e6) + " uH at every operating point with a core that is not saturated: at " +
                                  std::to_string(numberTurns) + " turns " + saturationMessage,
                                  numberTurns);
    }
    if (preferredValue == DimensionalValues::MINIMUM) {
        for (size_t operatingPointIndex = 0; operatingPointIndex < numberOperatingPoints; ++operatingPointIndex) {
            double inductance = inductanceAtPoint(numberTurns, operatingPointIndex);
            if (!(inductance >= desiredMagnetizingInductance)) {
                std::ostringstream reason;
                reason << "core '" << core.get_name().value_or("unnamed") << "' cannot reach the magnetizing inductance of "
                       << desiredMagnetizingInductance * 1e6 << " uH at every operating point: at " << numberTurns
                       << " turns, the most any point needs, operating point " << operatingPointIndex << " has "
                       << inductance * 1e6 << " uH";
                throw CalculationException(ErrorCode::CALCULATION_DIVERGED, reason.str());
            }
        }
    }
    return numberTurns;
}

int MagnetizingInductance::calculate_number_turns_at_operating_point(Core core, Coil coil, Inputs* inputs, size_t operatingPointIndex,
                                                                     DimensionalValues preferredValue, bool fewestTurnsAtMinimum) {
    // Single source of truth for "turns for a target inductance": the EXACT
    // inverse of calculate_inductance_from_number_turns_and_gapping (the model
    // the inductance filter uses), so the two can never disagree. The previous
    // implementation ran its own DC-bias permeability-refinement loop that was
    // ill-conditioned for gapped cores under heavy bias — it drove the looked-up
    // permeability toward (and below) zero and over-counted N ~100x (a gapped
    // ferrite flyback E-core: N 13 -> 1631). Instead: seed from the unbiased
    // reluctance, then Newton-step on L proportional to N^2 against the canonical
    // operating-point inductance, then ensure it clears the (rounded) target.
    double desiredMagnetizingInductance = resolve_dimensional_values(
        inputs->get_design_requirements().get_magnetizing_inductance(), preferredValue);

    if (desiredMagnetizingInductance <= 0 || coil.get_functional_description().empty()) {
        // Lm = 0 means "not specified" (see pre_process_inputs); nothing to size.
        return std::max<int>(1, coil.get_functional_description().empty()
                                ? 1 : static_cast<int>(coil.get_functional_description()[0].get_number_turns()));
    }

    double frequency = Defaults().coreAdviserFrequencyReference;
    double temperature = Defaults().ambientTemperature;
    OperatingPoint operatingPoint;
    OperatingPoint* operatingPointPtr = nullptr;
    if (inputs->get_operating_points().size() > 0) {
        operatingPoint = inputs->get_operating_point(operatingPointIndex);
        frequency = operatingPoint.get_mutable_excitations_per_winding()[0].get_frequency();
        temperature = prepare_sizing_operating_point(operatingPoint);
        operatingPointPtr = &operatingPoint;
    }

    // Unbiased reluctance seed: N0 = round(sqrt(L * R_core(mu_initial))).
    OpenMagnetics::InitialPermeability initialPermeability;
    ReluctanceModels reluctanceModelEnum;
    from_json(_models["gapReluctance"], reluctanceModelEnum);
    auto reluctanceModel = OpenMagnetics::ReluctanceModel::factory(reluctanceModelEnum);
    double initialMu = initialPermeability.get_initial_permeability(core.resolve_material(), temperature, std::nullopt, frequency);
    double seedReluctance = reluctanceModel->get_core_reluctance(core, initialMu).get_core_reluctance();
    int numberTurnsPrimary = std::max(1, static_cast<int>(std::round(std::sqrt(desiredMagnetizingInductance * seedReluctance))));

    if (operatingPointPtr == nullptr) {
        // No operating point: the unbiased seed is the exact answer.
        return numberTurnsPrimary;
    }

    // The solve evaluates the model at the same turn count several times (the Newton steps end on the count the
    // neighbour comparison and the checks below evaluate again). Each evaluation is kept by turn count and read
    // back when the evaluation would recompute exactly the same thing: when no evaluation can change what the next
    // one reads. That holds for a one-winding inductor whose excitation carries both its current and its voltage:
    // every evaluation then makes the current its magnetizing current afresh (stamp_magnetizing_current), never
    // writes the current or the voltage (the induced voltage is written only when the voltage is missing), and its
    // other edits (standardizing, power-of-two sampling) leave a point that already went through them as it is.
    // Any other operating point is evaluated every time, as before.
    struct TurnsEvaluation {
        MagnetizingInductanceOutput inductance;
        SignalDescriptor magneticFluxDensity;
        std::optional<DcBiasPoint> dcBiasPoint;
        // The flux density's harmonics were skipped (a line-cycle record, see LineCycleHarmonicsDeferral), to be computed
        // at this frequency if the count is the solve's answer.
        bool harmonicsSkipped;
        double harmonicsFrequency;
    };
    // This solve's evaluations may skip a line-cycle flux density's harmonics; restored on the way out.
    struct LineCycleHarmonicsScope {
        LineCycleHarmonicsDeferral previous;
        explicit LineCycleHarmonicsScope(const MagnetizingInductance* model) : previous(std::move(lineCycleHarmonicsDeferral)) {
            lineCycleHarmonicsDeferral = LineCycleHarmonicsDeferral{};
            lineCycleHarmonicsDeferral.model = model;
        }
        ~LineCycleHarmonicsScope() { lineCycleHarmonicsDeferral = std::move(previous); }
        LineCycleHarmonicsScope(const LineCycleHarmonicsScope&) = delete;
        LineCycleHarmonicsScope& operator=(const LineCycleHarmonicsScope&) = delete;
    };
    LineCycleHarmonicsScope lineCycleHarmonicsScope(this);
    std::map<int, TurnsEvaluation> evaluationsByTurns;
    bool evaluationsRepeatable = false;
    {
        const auto& excitations = operatingPoint.get_excitations_per_winding();
        evaluationsRepeatable = coil.get_functional_description().size() == 1 && excitations.size() == 1 &&
                                mas_access::current_ref(excitations[0]).has_value() &&
                                mas_access::voltage_ref(excitations[0]).has_value();
    }
    auto evaluateAtTurns = [&](int n) -> const TurnsEvaluation& {
        if (evaluationsRepeatable) {
            auto found = evaluationsByTurns.find(n);
            if (found != evaluationsByTurns.end()) {
                // The DC point of that evaluation, as recomputing it would leave it.
                _lastDcBiasPoint = found->second.dcBiasPoint;
                return found->second;
            }
        }
        coil.get_mutable_functional_description()[0].set_number_turns(static_cast<int64_t>(n));
        auto [inductanceOutput, magneticFluxDensity] = calculate_inductance_and_magnetic_flux_density(core, coil, operatingPointPtr);
        TurnsEvaluation evaluation{std::move(inductanceOutput), std::move(magneticFluxDensity), _lastDcBiasPoint,
                                   lineCycleHarmonicsDeferral.lastSkipped, lineCycleHarmonicsDeferral.lastFrequency};
        if (!evaluationsRepeatable) {
            evaluationsByTurns.clear();
        }
        return evaluationsByTurns.insert_or_assign(n, std::move(evaluation)).first->second;
    };

    // Evaluate the canonical operating-point inductance at a trial turn count.
    auto inductanceAtTurns = [&](int n) -> double {
        return resolve_dimensional_values(evaluateAtTurns(n).inductance.get_magnetizing_inductance());
    };

    // Newton on L proportional to N^2: corrects the seed up or down.
    for (int iteration = 0; iteration < 6; ++iteration) {
        double inductance = inductanceAtTurns(numberTurnsPrimary);
        if (inductance <= 0) break;
        int next = std::max(1, static_cast<int>(std::round(numberTurnsPrimary * std::sqrt(desiredMagnetizingInductance / inductance))));
        if (next == numberTurnsPrimary) break;
        numberTurnsPrimary = next;
    }
    if (preferredValue == DimensionalValues::MINIMUM) {
        // The caller asked for a lower bound (e.g. the core adviser sizes
        // against the minimum requirement): the target is a hard floor, so
        // bump until the operating inductance actually clears it (integer
        // rounding and real permeability rolloff can leave it just under).
        for (int bump = 0; bump < 100; ++bump) {
            double inductance = inductanceAtTurns(numberTurnsPrimary);
            if (inductance <= 0 || inductance >= desiredMagnetizingInductance) break;
            numberTurnsPrimary += 1;
        }
        if (fewestTurnsAtMinimum) {
            // TurnsTarget::AT_LEAST_MINIMUM: the FEWEST turns clearing the floor. The Newton steps can stop
            // above that count (their budget ends, or L is not proportional to N^2 under bias), and the
            // bump above only climbs: step down while one turn fewer still clears it.
            while (numberTurnsPrimary > 1 && inductanceAtTurns(numberTurnsPrimary) >= desiredMagnetizingInductance &&
                   inductanceAtTurns(numberTurnsPrimary - 1) >= desiredMagnetizingInductance) {
                numberTurnsPrimary -= 1;
            }
        }
    }
    else if (preferredValue == DimensionalValues::MAXIMUM) {
        // The caller asked for an upper bound: the target is a hard ceiling, so the answer is the
        // LARGEST turn count whose inductance stays at or below it (Alf, 2026-11-02: "Step down +
        // largest N"). Rounding to the nearest count returned 26 turns, 27.4 uH, against a 26.4 uH
        // maximum (T 21/12/14, 75-Series 26, 1 A dc). Step down until at or below the ceiling, then
        // up while the next count still is.
        while (numberTurnsPrimary > 1 && inductanceAtTurns(numberTurnsPrimary) > desiredMagnetizingInductance) {
            numberTurnsPrimary -= 1;
        }
        double inductanceAtOne = inductanceAtTurns(numberTurnsPrimary);
        if (numberTurnsPrimary == 1 && inductanceAtOne > desiredMagnetizingInductance) {
            std::ostringstream reason;
            reason << "core '" << core.get_name().value_or("unnamed") << "' cannot keep the magnetizing inductance at or below "
                   << desiredMagnetizingInductance * 1e6 << " uH: even 1 turn gives " << inductanceAtOne * 1e6 << " uH";
            throw CalculationException(ErrorCode::CALCULATION_DIVERGED, reason.str());
        }
        for (int bump = 0; bump < 100; ++bump) {
            double next = inductanceAtTurns(numberTurnsPrimary + 1);
            if (next <= 0 || next > desiredMagnetizingInductance) break;
            numberTurnsPrimary += 1;
        }
    }
    else {
        // A nominal/typical target is not a hard floor: integer turns cannot
        // hit it exactly, so pick the neighbour with the smallest absolute
        // error. Ceil-style bumping here accepted a +26.6% overshoot to avoid
        // a -0.6% undershoot (ABT #600).
        double bestError = std::numeric_limits<double>::infinity();
        int bestTurns = numberTurnsPrimary;
        for (int candidate : {numberTurnsPrimary - 1, numberTurnsPrimary, numberTurnsPrimary + 1}) {
            if (candidate < 1) {
                continue;
            }
            double inductance = inductanceAtTurns(candidate);
            if (inductance <= 0) {
                continue;
            }
            double error = std::abs(inductance - desiredMagnetizingInductance);
            if (error < bestError) {
                bestError = error;
                bestTurns = candidate;
            }
        }
        numberTurnsPrimary = bestTurns;
    }
    numberTurnsPrimary = std::max(1, numberTurnsPrimary);

    // ABT #1470: the Newton step above assumes L proportional to N^2 and stops after a fixed
    // budget; the count it returned was never checked against the model it inverts. Under a DC
    // bias that rolls a powder core's permeability off, L grows far slower than N^2 (a sendust
    // 75-Series 26 T 2.03/1.27/0.64 at 10 A dc: L ~ N^0.33 above a few hundred turns), so the
    // six steps walked to 118,109 turns and returned it while the model's inductance there was
    // 7.1 uH against a 17.6 uH minimum. Verify the answer: it must be finite, must not need a
    // core permeability below vacuum's (that is a core driven past saturation, where no turn
    // count buys inductance), and must actually meet the requirement.
    auto describeTarget = [&]() {
        std::ostringstream text;
        text << "core '" << core.get_name().value_or("unnamed") << "' cannot reach the magnetizing inductance of "
             << desiredMagnetizingInductance * 1e6 << " uH";
        return text.str();
    };
    TurnsEvaluation finalEvaluation = evaluateAtTurns(numberTurnsPrimary);
    if (finalEvaluation.harmonicsSkipped) {
        // The answer's flux density whole, as its evaluation would have computed it.
        const auto& fluxDensityWaveform = mas_access::waveform_ref(finalEvaluation.magneticFluxDensity).value();
        finalEvaluation.magneticFluxDensity.set_harmonics(Inputs::calculate_harmonics_data(fluxDensityWaveform, finalEvaluation.harmonicsFrequency));
        finalEvaluation.harmonicsSkipped = false;
    }
    const auto& finalInductanceOutput = finalEvaluation.inductance;
    const auto& finalFluxDensity = finalEvaluation.magneticFluxDensity;
    const auto finalDcBiasPoint = get_last_dc_bias_point();
    double finalInductance = resolve_dimensional_values(finalInductanceOutput.get_magnetizing_inductance());
    if (!std::isfinite(finalInductance) || finalInductance <= 0) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                                   describeTarget() + ": the inductance model returned " + std::to_string(finalInductance) +
                                   " H at " + std::to_string(numberTurnsPrimary) + " turns");
    }
    // ABT #1855 (Alf, 2026-10-14): only simulate gives numbers through saturation. A design operation
    // refuses a solution the saturation check flags (either criterion: B peak above B_sat at the
    // operating point's temperature, or the DC bias collapsing the permeability to the vacuum's), as the
    // advisers reject such a candidate. With mu = 1 under a collapsing bias the model's inductance is the
    // air-core one, so without this the solve returned the air-core turn count (T 2.03/1.27/0.64,
    // 75-Series 26, 10 A dc: 605 turns, H_dc 1.19 MA/m) as if it were a design.
    const auto saturation = sizing_saturation_verdict(core, finalFluxDensity, temperature, finalDcBiasPoint);
    if (saturation.saturates) {
        // The refused turn count travels with the exception (ABT #1875): the core adviser re-gaps from it.
        throw SaturationException(describeTarget() + " with a core that is not saturated: at " +
                                  std::to_string(numberTurnsPrimary) + " turns " +
                                  sizing_saturation_message(core, saturation.messageWithoutRemedy),
                                  numberTurnsPrimary);
    }
    // The same winding on the core as if its material had relative permeability 1: nothing
    // magnetic can carry less flux than vacuum, so an operating inductance below it is the
    // DC-bias roll-off extrapolated past saturation, not a design.
    double vacuumReluctance = reluctanceModel->get_core_reluctance(core, 1.0).get_core_reluctance();
    double vacuumInductance = pow(numberTurnsPrimary, 2) / vacuumReluctance;
    if (finalInductance < vacuumInductance) {
        std::ostringstream reason;
        reason << describeTarget() << ": at " << numberTurnsPrimary << " turns the DC bias drives the core past saturation "
               << "(operating inductance " << finalInductance * 1e6 << " uH is below the " << vacuumInductance * 1e6
               << " uH the same turns give with a relative permeability of 1)";
        throw CalculationException(ErrorCode::CALCULATION_DIVERGED, reason.str());
    }
    bool meetsRequirement;
    if (preferredValue == DimensionalValues::MINIMUM) {
        meetsRequirement = finalInductance >= desiredMagnetizingInductance;
    }
    else if (preferredValue == DimensionalValues::MAXIMUM) {
        meetsRequirement = finalInductance <= desiredMagnetizingInductance;
    }
    else {
        // Integer turns bracket the target: the neighbours' inductances straddle it. At one
        // turn a smaller target is the best any winding can do, and that stays an answer.
        double lower = numberTurnsPrimary > 1 ? inductanceAtTurns(numberTurnsPrimary - 1) : 0;
        double upper = inductanceAtTurns(numberTurnsPrimary + 1);
        meetsRequirement = std::min(lower, upper) <= desiredMagnetizingInductance &&
                           desiredMagnetizingInductance <= std::max(lower, upper);
    }
    if (!meetsRequirement) {
        std::ostringstream reason;
        reason << describeTarget() << ": the turns solve stopped at " << numberTurnsPrimary << " turns with "
               << finalInductance * 1e6 << " uH, and the DC-bias permeability roll-off keeps the inductance "
               << "from growing with the square of the turns, so more turns do not converge on the target";
        throw CalculationException(ErrorCode::CALCULATION_DIVERGED, reason.str());
    }

    return numberTurnsPrimary;
}

int MagnetizingInductance::calculate_number_turns_from_gapping_and_inductance(Core core, Inputs* inputs, DimensionalValues preferredValue) {
    // Legacy 3-argument shim (no coil) — see header. Builds the single-primary-
    // winding coil the old coil-less implementation implicitly assumed (one
    // winding on this core's bobbin) and forwards to the canonical coil-aware
    // overload. Magnetizing inductance referred to the primary (N^2 / R_core) is
    // independent of wire gauge and winding layout, so the placeholder winding
    // does not bias the result; the canonical version overwrites its turn count
    // while solving. Multi-winding callers must use the coil-taking overload.
    Coil coil;
    coil.set_bobbin(Bobbin::create_quick_bobbin(core));
    Winding winding;
    winding.set_name("winding 0");
    winding.set_number_turns(1);
    winding.set_number_parallels(1);
    winding.set_isolation_side_from_index(0);
    winding.set_wire("Round 0.475 - Grade 1");
    coil.get_mutable_functional_description().push_back(winding);
    // No wind() needed: the canonical path derives Lm from the core reluctance and
    // functional_description turn count, never from wound turn positions (the
    // coil-aware tests pass an unwound coil too).
    return calculate_number_turns_from_gapping_and_inductance(core, coil, inputs, preferredValue);
}

double MagnetizingInductance::calculate_gap_from_saturation_constraint(Core core,
                                                                       Inputs* inputs,
                                                                       double targetMagneticFluxDensity,
                                                                       double magnetizingCurrentPeak) {
    RequiredTurnsRatiosScope requiredTurnsRatiosScope(*this, *inputs);
    double desiredMagnetizingInductance = resolve_dimensional_values(inputs->get_design_requirements().get_magnetizing_inductance(), DimensionalValues::NOMINAL);
    double effectiveArea = core.get_processed_description()->get_effective_parameters().get_effective_area();
    
    ReluctanceModels reluctanceModelEnum;
    from_json(_models["gapReluctance"], reluctanceModelEnum);
    auto reluctanceModel = OpenMagnetics::ReluctanceModel::factory(reluctanceModelEnum);
    
    // Start with energy-based gap as initial guess:
    // 0.5*L*I^2 = B^2/(2*mu0) * A * g  =>  g = mu0*L*I^2 / (A*B^2)
    // (a spurious factor 2 here used to double the initial guess, and since the
    // search below only ever GROWS the gap, it was returned as-is)
    auto constants = OpenMagnetics::Constants();
    double initialGap = (desiredMagnetizingInductance * pow(magnetizingCurrentPeak, 2) * constants.vacuumPermeability) /
                        (effectiveArea * pow(targetMagneticFluxDensity, 2));
    
    double gapLength = initialGap;
    const double gapStepFactor = 1.5;  // Increase gap by 50% per iteration
    const int maxIterations = 15;
    double lastGapTried = gapLength;
    double lastMagneticFluxDensityPeak = 0;
    
    for (int iteration = 0; iteration < maxIterations; ++iteration) {
        // Create core with current gap
        Core testCore = core;
        auto columns = testCore.get_processed_description().value().get_columns();
        
        auto basicCentralGap = CoreGap();
        basicCentralGap.set_type(GapType::SUBTRACTIVE);
        basicCentralGap.set_length(gapLength);
        basicCentralGap.set_area(columns[0].get_area());
        
        auto basicLateralGap = CoreGap();
        basicLateralGap.set_type(GapType::RESIDUAL);
        basicLateralGap.set_length(constants.residualGap);
        
        std::vector<CoreGap> gapping;
        gapping.push_back(basicCentralGap);
        for (size_t i = 1; i < columns.size(); ++i) {
            auto lateralGap = basicLateralGap;
            lateralGap.set_area(columns[i].get_area());
            gapping.push_back(lateralGap);
        }
        testCore.get_mutable_functional_description().set_gapping(gapping);
        testCore.process_gap_or_throw();
        
        // Core reluctance from the reluctance model (ABT #1766: one value for every caller), using the MATERIAL's
        // initial permeability (a hardcoded 2000 skewed the search for powder cores with μr 14-125 and
        // high-permeability MnZn ferrites alike)
        double initialPermeabilityValue = InitialPermeability::get_initial_permeability(testCore.resolve_material());
        double coreReluctance = reluctanceModel->get_ungapped_core_reluctance(testCore, initialPermeabilityValue);
        
        // Gap reluctance: R_gap = l_gap / (μ₀ * A_gap)
        double gapArea = columns[0].get_area();
        double gapReluctance = gapLength / (constants.vacuumPermeability * gapArea);
        
        double totalReluctance = coreReluctance + gapReluctance;
        
        // Calculate turns for this gap to achieve target inductance
        int numberTurns = std::round(sqrt(desiredMagnetizingInductance * totalReluctance));
        numberTurns = std::max(1, numberTurns);
        
        // Calculate B-field: B = (N * I) / (R_total * A_e)
        double magneticFlux = numberTurns * magnetizingCurrentPeak / totalReluctance;
        double bPeak = magneticFlux / effectiveArea;
        
        // Check convergence
        if (bPeak <= targetMagneticFluxDensity) {
            return gapLength;
        }
        lastGapTried = gapLength;
        lastMagneticFluxDensityPeak = bPeak;
        
        // Increase gap for next iteration
        gapLength *= gapStepFactor;
    }
    
    // Not converged. This used to return the 16th gap, one that was never evaluated (ABT #1872).
    throw CalculationException(ErrorCode::CALCULATION_DIVERGED,
                               "calculate_gap_from_saturation_constraint: core " + core.get_name().value_or("(unnamed)") +
                               " still reaches B = " + std::to_string(lastMagneticFluxDensityPeak) + " T above the target " +
                               std::to_string(targetMagneticFluxDensity) + " T with a gap of " + std::to_string(lastGapTried) +
                               " m after " + std::to_string(maxIterations) + " steps from the energy-based " +
                               std::to_string(initialGap) + " m");
}

Core get_core_with_ground_gapping(Core core, double gapLength) {
    auto constants = OpenMagnetics::Constants();
    auto basicCentralGap = CoreGap();
    basicCentralGap.set_type(GapType::SUBTRACTIVE);
    basicCentralGap.set_length(gapLength);
    auto basicLateralGap = CoreGap();
    basicLateralGap.set_type(GapType::RESIDUAL);
    basicLateralGap.set_length(constants.residualGap);
    std::vector<CoreGap> gapping;
    gapping.push_back(basicCentralGap);
    for (size_t i = 0; i < core.get_processed_description().value().get_columns().size() - 1; ++i) {
        gapping.push_back(basicLateralGap);
    }
    core.get_mutable_functional_description().set_gapping(gapping);
    core.process_gap_or_throw();
    return core;
}

Core get_core_with_distributed_gapping(Core core, double gapLength, size_t numberDistributedGaps) {
    auto constants = OpenMagnetics::Constants();
    auto basicCentralGap = CoreGap();
    basicCentralGap.set_type(GapType::SUBTRACTIVE);
    basicCentralGap.set_length(gapLength);
    auto basicLateralGap = CoreGap();
    basicLateralGap.set_type(GapType::RESIDUAL);
    basicLateralGap.set_length(constants.residualGap);
    std::vector<CoreGap> gapping;
    for (size_t i = 0; i < numberDistributedGaps; ++i) {
        gapping.push_back(basicCentralGap);
    }
    for (size_t i = 0; i < core.get_processed_description().value().get_columns().size() - 1; ++i) {
        gapping.push_back(basicLateralGap);
    }
    core.get_mutable_functional_description().set_gapping(gapping);
    core.process_gap_or_throw();
    return core;
}

Core get_core_with_spacer_gapping(Core core, double gapLength) {
    auto basicCentralGap = CoreGap();
    basicCentralGap.set_type(GapType::ADDITIVE);
    basicCentralGap.set_length(gapLength);
    auto basicLateralGap = CoreGap();
    basicLateralGap.set_type(GapType::ADDITIVE);
    basicLateralGap.set_length(gapLength);
    std::vector<CoreGap> gapping;
    gapping.push_back(basicCentralGap);
    for (size_t i = 0; i < core.get_processed_description().value().get_columns().size() - 1; ++i) {
        gapping.push_back(basicLateralGap);
    }
    core.get_mutable_functional_description().set_gapping(gapping);
    core.process_gap_or_throw();
    return core;
}

std::vector<CoreGap> MagnetizingInductance::calculate_gapping_from_number_turns_and_inductance(Core core,
                                                                                               Coil coil,
                                                                                               Inputs* inputs,
                                                                                               GappingType gappingType,
                                                                                               size_t decimals) {
    RequiredTurnsRatiosScope requiredTurnsRatiosScope(*this, *inputs);
    double frequency = Defaults().coreAdviserFrequencyReference;
    double temperature = Defaults().ambientTemperature;
    // A primary with a current and no voltage: everything this function does to the operating point it also stores
    // into inputs' first operating point (set_current_as_magnetizing_current, then the induced voltage), so it edits
    // that operating point in place instead of a copy written back twice. Otherwise it works on a copy, which keeps
    // the edits (the voltage path's stamped magnetizing current) out of inputs.
    const bool editsInputsInPlace = inputs->get_operating_points().size() > 0 &&
                                    !mas_access::voltage_ref(inputs->get_operating_points()[0].get_excitations_per_winding()[0]) &&
                                    mas_access::current_ref(inputs->get_operating_points()[0].get_excitations_per_winding()[0]);
    OperatingPoint copiedOperatingPoint;
    OperatingPoint& operatingPoint = editsInputsInPlace ? inputs->get_mutable_operating_points()[0] : copiedOperatingPoint;
    // What this function reads of the primary excitation, as it stood when read: whether it has a voltage, a
    // current and a magnetizing current. The excitation itself is copied only where it is passed on
    // (calculate_induced_voltage below), from the state it had when it was read.
    bool excitationHasVoltage = false;
    bool excitationHasCurrent = false;
    bool excitationHasMagnetizingCurrent = false;
    std::optional<OperatingPointExcitation> excitationAsRead;
    auto read_primary_excitation = [&]() {
        const auto& primary = operatingPoint.get_excitations_per_winding()[0];
        excitationHasVoltage = mas_access::voltage_ref(primary).has_value();
        excitationHasCurrent = mas_access::current_ref(primary).has_value();
        excitationHasMagnetizingCurrent = mas_access::magnetizing_current_ref(primary).has_value();
        excitationAsRead.reset();
        if (!excitationHasVoltage && excitationHasCurrent) {
            excitationAsRead = primary;  // calculate_induced_voltage reads it below
        }
    };

    auto constants = OpenMagnetics::Constants();
    if (inputs->get_operating_points().size() > 0) {
        if (!editsInputsInPlace) {
            operatingPoint = inputs->get_operating_points()[0];
        }
        read_primary_excitation();
        temperature = operatingPoint.get_conditions().get_ambient_temperature();
        frequency = operatingPoint.get_excitations_per_winding()[0].get_frequency();
    }

    double numberTurnsPrimary = coil.get_functional_description()[0].get_number_turns();
    double desiredMagnetizingInductance = resolve_dimensional_values(inputs->get_design_requirements().get_magnetizing_inductance());

    // ABT #635: a caller may hand us a Core built from a bare functionalDescription (no
    // processedDescription yet) -- that is a legal MAS core and every neighbouring entry point
    // accepts it. Dereferencing the optional unconditionally turned that into an opaque
    // "bad optional access" for the whole API. Process it here instead, exactly as
    // calculate_core_maximum_magnetic_energy() and friends already do. `core` is taken BY VALUE,
    // so processing it is local to this call and cannot surprise the caller.
    if (!core.get_processed_description()) {
        core.process_data();
        core.process_gap_or_throw();
    }
    double effectiveArea = core.get_processed_description()->get_effective_parameters().get_effective_area();
    OpenMagnetics::InitialPermeability initialPermeability;
    size_t timeout;
    double currentInitialPermeability;

    ReluctanceModels reluctanceModelEnum;
    from_json(_models["gapReluctance"], reluctanceModelEnum);
    auto reluctanceModel = OpenMagnetics::ReluctanceModel::factory(reluctanceModelEnum);
    double neededTotalReluctance = pow(numberTurnsPrimary, 2) / desiredMagnetizingInductance;

    currentInitialPermeability = initialPermeability.get_initial_permeability(core.resolve_material(), temperature, std::nullopt, frequency);

    if (!excitationHasVoltage && excitationHasCurrent) {
        Inputs::set_current_as_magnetizing_current(&operatingPoint);
        if (!editsInputsInPlace) {
            inputs->set_operating_point_by_index(operatingPoint, 0);
        }
    }

    // ABT #1902: a voltage fixes the flux by Faraday, and the magnetizing current at the target inductance is
    // the one the inductance model derives from it for the gapped core (stamp_magnetizing_current, which with a
    // voltage honours a carried magnetizing current only on a single-winding inductor with no winding current,
    // ABT #1814). A carried one was derived for another inductance (a
    // converter model's minimum Lm): read against the target's reluctance it scaled B by the ratio of the two
    // inductances (a forward transformer gapped to 364 uH, its current derived for 84.2 uH: 0.65 T for 0.15 T).
    if (excitationHasVoltage) {
        stamp_magnetizing_current(&operatingPoint, core, coil, _topology, _requiredTurnsRatios, desiredMagnetizingInductance, frequency);
        read_primary_excitation();
    }

    // DC bias (ABT #1093). The flux density the target inductance imposes is known
    // (B = N·I/(R·Ae) with the NEEDED reluctance: at the solution the gapped core has
    // exactly that reluctance), and the material permeability under that bias is its
    // reversible permeability at the field strength that carries B on the material's
    // own magnetisation curve. The former fixed-point iteration µ ← µ(B/(µ0·µ)) is a
    // secant through the incremental curve; it diverges wherever |dµ/dH|·B/(µ0·µ²) > 1,
    // the knee of any ferrite, ran away to a saturated permeability, and the search then
    // clamped at the residual gap for any target above a few tens of µH.
    bool solvedUnderDcBias = false;
    if (excitationHasMagnetizingCurrent) {
        auto magneticFlux = OpenMagnetics::MagneticField::calculate_magnetic_flux(mas_access::magnetizing_current_ref(operatingPoint.get_excitations_per_winding()[0]).value(), neededTotalReluctance, numberTurnsPrimary, operatingPoint.get_excitations_per_winding()[0].get_frequency());
        auto magneticFluxDensity = OpenMagnetics::MagneticField::calculate_magnetic_flux_density(magneticFlux, effectiveArea);
        // The bias point the inductance model evaluates the gapped core at (ABT #2394): the time average of B, or
        // the envelope's peak of a line-cycle record. Not the processed offset, the waveform's midpoint.
        double biasFluxDensity = calculate_bias_flux_density(magneticFluxDensity, Inputs::get_switching_frequency(operatingPoint.get_excitations_per_winding()[0]));
        auto material = core.resolve_material();
        std::optional<DcBiasPoint> dcBiasPoint;
        solvedUnderDcBias = biasFluxDensity > 0;
        if (biasFluxDensity > 0) {
            double biasFieldStrength = InitialPermeability::get_magnetic_field_dc_bias_for_flux_density(material, biasFluxDensity, temperature, frequency);
            currentInitialPermeability = initialPermeability.get_initial_permeability(material, temperature, biasFieldStrength, frequency);
            dcBiasPoint = DcBiasPoint{biasFieldStrength, temperature, frequency, std::nullopt};
        }
        // ABT #1855 (Alf, 2026-10-14): a design operation refuses a solution the saturation check flags
        // (either criterion), as the advisers reject such a candidate; only simulate gives numbers through
        // saturation. At the solution the gapped core carries the flux the target inductance imposes
        // (computed above with the needed reluctance). Without this, a bias that collapses the
        // permeability model to the vacuum's while the curve's B stays under B_sat (3C95, 3C96) was sized
        // with mu_r = 1: an air-core gap returned as a design.
        const auto saturation = ResultsAnalyzer::check_saturation(material, ResultsAnalyzer::get_peak_flux_density(magneticFluxDensity),
                                                                  temperature, 1.0, dcBiasPoint);
        if (saturation.saturates) {
            std::ostringstream reason;
            reason << "No gap of core '" << core.get_name().value_or("unnamed") << "' holds " << desiredMagnetizingInductance * 1e6
                   << " uH with " << numberTurnsPrimary << " turns and a core that is not saturated: " << saturation.message;
            throw SaturationException(reason.str());
        }
    }

    if (!excitationHasVoltage && excitationHasCurrent) {
        operatingPoint.get_mutable_excitations_per_winding()[0].set_voltage(Inputs::calculate_induced_voltage(excitationAsRead.value(), desiredMagnetizingInductance));
        if (!editsInputsInPlace) {
            inputs->set_operating_point_by_index(operatingPoint, 0);
        }
    }

    double gapLength = constants.residualGap;
    double gapLengthModification = constants.initialGapLengthForSearching;
    bool increasingGap = true;
    double fringingFactorOneGap = 0;

    double reluctance = 0;
    size_t numberDistributedGaps = 3;
    timeout = 100;
    Core gappedCore;

    // ABT #2074: a ground or spacer gap is one slab in the winding column, so it can be no longer
    // than the column. The search steps up 1 mm at a time with nothing bounding it, and past the
    // column it built cores that Core refused ("gap of length 0.013005 m does not fit the winding
    // column (column height 0.0128 m)"), thousands of times per Henry corpus run. Bound it here:
    // when even a gap the full length of the column leaves the reluctance short of the target's,
    // no gap of this core reaches the inductance, and that is said once, with the numbers.
    std::optional<double> maximumGapLength;
    if (gappingType == GappingType::GROUND || gappingType == GappingType::SPACER) {
        // By value: get_processed_description() returns the optional by value, so a reference into it dangled at the end
        // of this statement (ABT #2097: the WASM build read the freed vector as empty and dropped every candidate).
        const auto columns = core.get_processed_description()->get_columns();
        if (columns.empty()) {
            throw CoreNotProcessedException("core '" + core.get_name().value_or("unnamed") + "' has no columns to gap");
        }
        maximumGapLength = columns[0].get_height();
        Core longestGapCore = gappingType == GappingType::GROUND ? get_core_with_ground_gapping(core, maximumGapLength.value())
                                                                 : get_core_with_spacer_gapping(core, maximumGapLength.value());
        const double longestGapReluctance = reluctanceModel->get_core_reluctance(longestGapCore, currentInitialPermeability).get_core_reluctance();
        if (longestGapReluctance < neededTotalReluctance) {
            std::ostringstream reason;
            reason << "No gap of core '" << core.get_name().value_or("unnamed") << "' brings " << numberTurnsPrimary
                   << " turns down to " << desiredMagnetizingInductance * 1e6 << " uH: a gap the full "
                   << maximumGapLength.value() * 1e3 << " mm of its winding column still gives "
                   << pow(numberTurnsPrimary, 2) / longestGapReluctance * 1e6 << " uH";
            throw GapException(reason.str());
        }
    }

    while (true) {
        reluctance = 0;
        switch (gappingType) {
            case GappingType::GROUND:
                gappedCore = get_core_with_ground_gapping(core, gapLength);
                break;
            case GappingType::SPACER:
                gappedCore = get_core_with_spacer_gapping(core, gapLength);
                break;
            case GappingType::RESIDUAL:
                throw GapException("Residual type cannot be chosen to calculate the needed gapping");
                break;
            case GappingType::DISTRIBUTED:
                while (numberDistributedGaps > 3) {
                    gappedCore = get_core_with_distributed_gapping(core, gapLength, numberDistributedGaps);
                    fringingFactorOneGap = reluctanceModel->get_gap_reluctance(gappedCore.get_gapping()[0], gappedCore.get_magnetic_flux_density_saturation(temperature, true)).get_fringing_factor();
                    if (fringingFactorOneGap < constants.minimumDistributedFringingFactor &&
                        numberDistributedGaps > 1) {
                        gapLength *= numberDistributedGaps;
                        numberDistributedGaps -= 2;
                        gapLength /= numberDistributedGaps;
                    }
                    else {
                        break;
                    }
                }
                while (true) {
                    gappedCore = get_core_with_distributed_gapping(core, gapLength, numberDistributedGaps);
                    fringingFactorOneGap = reluctanceModel->get_gap_reluctance(gappedCore.get_gapping()[0], gappedCore.get_magnetic_flux_density_saturation(temperature, true)).get_fringing_factor();
                    if (fringingFactorOneGap > constants.maximumDistributedFringingFactor) {
                        gapLength *= numberDistributedGaps;
                        numberDistributedGaps += 2;
                        gapLength /= numberDistributedGaps;
                    }
                    else {
                        break;
                    }
                }
                break;
            default:
                throw GapException("Unknown type of gap, options are {GROUND, SPACER, RESIDUAL, DISTRIBUTED}");
        }

        auto magnetizingInductanceOutput = reluctanceModel->get_core_reluctance(gappedCore, currentInitialPermeability);
        reluctance = magnetizingInductanceOutput.get_core_reluctance();

        if (fabs(neededTotalReluctance - reluctance) / neededTotalReluctance < 0.001 || timeout == 0) {
            break;
        }
        else {
            if (neededTotalReluctance < reluctance && increasingGap) {
                increasingGap = false;
                gapLengthModification = std::max(gapLengthModification / 2., constants.residualGap);
            }
            if (neededTotalReluctance > reluctance && !increasingGap) {
                increasingGap = true;
                gapLengthModification = std::max(gapLengthModification / 2., constants.residualGap);
            }
            if (increasingGap) {
                gapLength += gapLengthModification;
                if (maximumGapLength && gapLength > maximumGapLength.value()) {
                    // The full column is known to reach the target (checked above): step back from it.
                    gapLength = maximumGapLength.value();
                }
            }
            else {
                gapLength = std::max(constants.residualGap, gapLength - gapLengthModification);
            }

            timeout--;
        }
    }

    // ABT #2502 follow-up (Alf, 2026-11-23): under a DC bias the search above sizes the gap with the flux the target
    // imposes through the needed reluctance, a straight line, and reads the material's permeability once at that
    // bias. The inductance model reads the same design on the B(H) curve (the gap's load line, the peak anchor of
    // ABT #2502), and near the knee the two part: on the ABT #1809 flyback (E 42/21/15 DMR96, 20:20 turns, 12-14 A at
    // 100 kHz) a gap solved for 75 uH read back 72.3 uH, one for 80 uH 52 uH and one for 85 uH 1 uH, a collapsed core
    // returned as a design. The gap is now the one at which the model itself gives the target, on the model's stable
    // branch, where the inductance falls as the gap grows. Below the gap of its peak the bias pushes the core into its
    // knee and the inductance falls as the gap shrinks (72.4 uH at 1.59 mm on that flyback, 41 uH at 1.1 mm). When no
    // gap reaches the target, that is said with the largest inductance found.
    if (solvedUnderDcBias) {
        const double modelTolerance = 0.001;  // The reluctance search's own.
        const double gapStep = 1.1;
        const size_t maximumModelEvaluations = 80;
        size_t modelEvaluations = 0;
        // The operating point as the design will be evaluated: inputs' own, edited in place above when it is.
        const OperatingPoint operatingPointOfDesign = inputs->get_operating_points()[0];
        std::pair<MagnetizingInductanceOutput, SignalDescriptor> lastModelResult;
        // The largest inductance the model gave on the way, and its gap: what is reported when no gap holds the target.
        double largestInductance = 0;
        double largestInductanceGap = 0;
        auto build_gapped_core = [&](double length) -> Core {
            switch (gappingType) {
                case GappingType::GROUND:
                    return get_core_with_ground_gapping(core, length);
                case GappingType::SPACER:
                    return get_core_with_spacer_gapping(core, length);
                case GappingType::DISTRIBUTED:
                    return get_core_with_distributed_gapping(core, length, numberDistributedGaps);
                default:
                    throw GapException("Unknown type of gap, options are {GROUND, SPACER, DISTRIBUTED}");
            }
        };
        auto model_inductance = [&](double length) -> double {
            if (modelEvaluations == maximumModelEvaluations) {
                std::ostringstream reason;
                reason << "The gap of core '" << core.get_name().value_or("unnamed") << "' for " << desiredMagnetizingInductance * 1e6
                       << " uH with " << numberTurnsPrimary << " turns did not settle on the inductance model in " << maximumModelEvaluations
                       << " evaluations (last gap " << length * 1e3 << " mm)";
                throw GapException(reason.str());
            }
            ++modelEvaluations;
            auto evaluatedOperatingPoint = operatingPointOfDesign;
            lastModelResult = calculate_inductance_and_magnetic_flux_density(build_gapped_core(length), coil, &evaluatedOperatingPoint);
            const double modelInductance = resolve_dimensional_values(lastModelResult.first.get_magnetizing_inductance());
            if (modelInductance > largestInductance) {
                largestInductance = modelInductance;
                largestInductanceGap = length;
            }
            return modelInductance;
        };
        auto no_gap_holds_it = [&](std::optional<std::pair<double, double>> unbiasedBound) {
            std::ostringstream reason;
            reason << "No gap of core '" << core.get_name().value_or("unnamed") << "' holds " << desiredMagnetizingInductance * 1e6
                   << " uH with " << numberTurnsPrimary << " turns under this DC bias: the gaps tried give at most " << largestInductance * 1e6
                   << " uH (a " << largestInductanceGap * 1e3 << " mm gap), a smaller gap lets the bias push the core into its knee";
            if (unbiasedBound) {
                reason << ", and from " << unbiasedBound->first * 1e3 << " mm up even the unbiased core gives only " << unbiasedBound->second * 1e6 << " uH";
            }
            else {
                reason << ", and the gap reached the full " << maximumGapLength.value() * 1e3 << " mm of the winding column";
            }
            return SaturationException(reason.str());
        };
        auto last_point_saturates = [&]() {
            return ResultsAnalyzer::check_saturation(core.resolve_material(), ResultsAnalyzer::get_peak_flux_density(lastModelResult.second),
                                                     temperature, 1.0, get_last_dc_bias_point()).saturates;
        };
        auto bounded_upwards = [&](double length) {
            return maximumGapLength ? std::min(length, maximumGapLength.value()) : length;
        };
        auto above_column = [&](double inductance) {
            std::ostringstream reason;
            reason << "No gap of core '" << core.get_name().value_or("unnamed") << "' brings " << numberTurnsPrimary << " turns down to "
                   << desiredMagnetizingInductance * 1e6 << " uH under this DC bias: a gap the full " << maximumGapLength.value() * 1e3
                   << " mm of its winding column still gives " << inductance * 1e6 << " uH";
            return GapException(reason.str());
        };

        double gap = gapLength;
        double inductance = model_inductance(gap);
        if (fabs(inductance / desiredMagnetizingInductance - 1) > modelTolerance) {
            // A bracket on the stable branch: inductance at least the target at the smaller gap, at most at the larger.
            double smallerGap, smallerGapInductance, largerGap, largerGapInductance;
            // Set when the stable branch is short of the target down to the residual gap, which is then the answer.
            bool atResidualGap = false;
            auto bracket_upwards = [&](double fromGap, double fromInductance) {
                // From a gap whose inductance exceeds the target, grow the gap until it no longer does: a crossing
                // downwards as the gap grows is on the stable branch.
                while (true) {
                    if (maximumGapLength && fromGap >= maximumGapLength.value()) {
                        throw above_column(fromInductance);
                    }
                    double nextGap = bounded_upwards(fromGap * gapStep);
                    double nextInductance = model_inductance(nextGap);
                    if (nextInductance <= desiredMagnetizingInductance) {
                        smallerGap = fromGap;
                        smallerGapInductance = fromInductance;
                        largerGap = nextGap;
                        largerGapInductance = nextInductance;
                        return;
                    }
                    fromGap = nextGap;
                    fromInductance = nextInductance;
                }
            };
            if (inductance > desiredMagnetizingInductance) {
                bracket_upwards(gap, inductance);
            }
            else {
                // Short of the target. On the stable branch the inductance rises as the gap shrinks, up to a peak below
                // which the bias pushes the core into its knee: shrink while it rises. Anywhere else (a core collapsed
                // at this gap, or past that peak) the target, if any gap reaches it, lies at a larger gap: climb,
                // stepping at least a tenth of a millimetre (a collapsed core reads flat at the residual gap), until the
                // inductance reaches it. Between the knee and the peak the inductance can fall as the gap grows before
                // it rises to the peak, so the climb ends only where no larger gap can reach the target: a DC bias only
                // lowers the material's permeability, so a gap whose unbiased inductance is short of the target bounds
                // every larger one.
                bool bracketed = false;
                if (!last_point_saturates()) {
                    double previousGap = gap;
                    double previousInductance = inductance;
                    bool risesAsTheGapShrinks = true;
                    if (previousGap <= constants.residualGap) {
                        risesAsTheGapShrinks = model_inductance(bounded_upwards(previousGap * gapStep)) < previousInductance;
                    }
                    while (risesAsTheGapShrinks && previousGap > constants.residualGap) {
                        double nextGap = std::max(constants.residualGap, previousGap / gapStep);
                        double nextInductance = model_inductance(nextGap);
                        if (nextInductance >= desiredMagnetizingInductance) {
                            smallerGap = nextGap;
                            smallerGapInductance = nextInductance;
                            largerGap = previousGap;
                            largerGapInductance = previousInductance;
                            bracketed = true;
                            break;
                        }
                        if (nextInductance < previousInductance) {
                            risesAsTheGapShrinks = false;
                            break;
                        }
                        previousGap = nextGap;
                        previousInductance = nextInductance;
                    }
                    if (!bracketed && risesAsTheGapShrinks) {
                        // The stable branch reaches the residual gap short of the target: the residual gap, which the
                        // search above returns for a target beyond it without a bias too.
                        atResidualGap = true;
                        gap = constants.residualGap;
                        inductance = model_inductance(gap);
                    }
                }
                if (!bracketed && !atResidualGap) {
                    const double unbiasedPermeability = initialPermeability.get_initial_permeability(core.resolve_material(), temperature, std::nullopt, frequency);
                    double climbingGap = gap;
                    while (true) {
                        if (maximumGapLength && climbingGap >= maximumGapLength.value()) {
                            throw no_gap_holds_it(std::nullopt);
                        }
                        climbingGap = bounded_upwards(std::max(climbingGap * gapStep, climbingGap + 1e-4));
                        const double unbiasedInductance = pow(numberTurnsPrimary, 2) /
                            reluctanceModel->get_core_reluctance(build_gapped_core(climbingGap), unbiasedPermeability).get_core_reluctance();
                        if (unbiasedInductance < desiredMagnetizingInductance) {
                            throw no_gap_holds_it(std::make_pair(climbingGap, unbiasedInductance));
                        }
                        double climbingInductance = model_inductance(climbingGap);
                        if (climbingInductance >= desiredMagnetizingInductance) {
                            bracket_upwards(climbingGap, climbingInductance);
                            break;
                        }
                    }
                }
            }
            if (!atResidualGap) {
                // Regula falsi (Illinois) on the bracket.
                double smallerGapExcess = smallerGapInductance - desiredMagnetizingInductance;
                double largerGapExcess = largerGapInductance - desiredMagnetizingInductance;
                int lastMovedEnd = 0;
                // ABT #2550: the bracket can close on a step of the model's L(gap) rather than on a root. On an LLC
                // transformer (E 19/8/5 DMR25, 33 turns, 287 uH) the DC the magnetizing current is anchored with
                // depends on L itself, the DMR25 permeability rises with that bias at a few A/m, and the model's DC
                // solve has two operating points there: L falls from 287.31 to 284.81 uH (H_dc 1.87 -> 0.90 A/m)
                // between two gaps 1e-16 m apart, and the target's 0.1 % band lies inside the step. Illinois then
                // closed the bracket to the last bit and spent the evaluation budget on one gap. A bracket narrower
                // than a billionth of its gap holds no root of a continuous L(gap) (that would need |dlnL/dlng| above
                // 1e6): no gap gives the target within the tolerance, and that is said with both sides of the step.
                const double stepRelativeWidth = 1e-9;
                while (true) {
                    if (largerGap - smallerGap <= stepRelativeWidth * largerGap) {
                        std::ostringstream reason;
                        reason << "No gap of core '" << core.get_name().value_or("unnamed") << "' gives " << desiredMagnetizingInductance * 1e6
                               << " uH with " << numberTurnsPrimary << " turns within " << modelTolerance * 100
                               << " %: the inductance model steps across it at a gap of " << smallerGap * 1e3 << " mm, from "
                               << smallerGapInductance * 1e6 << " uH to " << largerGapInductance * 1e6
                               << " uH (its DC-bias solve has two operating points there)";
                        throw GapTargetNotReachableException(reason.str());
                    }
                    gap = smallerGap - smallerGapExcess * (largerGap - smallerGap) / (largerGapExcess - smallerGapExcess);
                    if (!(gap > smallerGap && gap < largerGap)) {
                        gap = 0.5 * (smallerGap + largerGap);
                    }
                    inductance = model_inductance(gap);
                    double excess = inductance - desiredMagnetizingInductance;
                    if (fabs(excess) <= modelTolerance * desiredMagnetizingInductance) {
                        break;
                    }
                    if (excess > 0) {
                        smallerGap = gap;
                        smallerGapInductance = inductance;
                        smallerGapExcess = excess;
                        if (lastMovedEnd == -1) {
                            largerGapExcess /= 2;
                        }
                        lastMovedEnd = -1;
                    }
                    else {
                        largerGap = gap;
                        largerGapInductance = inductance;
                        largerGapExcess = excess;
                        if (lastMovedEnd == 1) {
                            smallerGapExcess /= 2;
                        }
                        lastMovedEnd = 1;
                    }
                }
            }
        }
        // The design is refused when the model flags it saturated at that gap (ABT #1855), as above at the target's flux.
        const auto lastDcBiasPoint = get_last_dc_bias_point();
        const auto saturation = ResultsAnalyzer::check_saturation(core.resolve_material(), ResultsAnalyzer::get_peak_flux_density(lastModelResult.second),
                                                                  temperature, 1.0, lastDcBiasPoint);
        if (saturation.saturates) {
            std::ostringstream reason;
            reason << "No gap of core '" << core.get_name().value_or("unnamed") << "' holds " << desiredMagnetizingInductance * 1e6
                   << " uH with " << numberTurnsPrimary << " turns and a core that is not saturated: " << saturation.message;
            throw SaturationException(reason.str());
        }
        gapLength = gap;
    }

    gapLength = std::max(constants.residualGap, roundFloat(gapLength, decimals));
    if (maximumGapLength && gapLength > maximumGapLength.value()) {
        // Rounding up past the column is rounding to a gap that does not exist: round down instead.
        gapLength = std::floor(maximumGapLength.value() * pow(10, decimals)) / pow(10, decimals);
    }

    switch (gappingType) {
        case GappingType::GROUND:
            return get_core_with_ground_gapping(core, gapLength).get_gapping();
        case GappingType::SPACER:
            return get_core_with_spacer_gapping(core, gapLength).get_gapping();
        case GappingType::RESIDUAL:
            throw GapException("Residual type cannot be chosen to calculate the needed gapping");
            break;
        case GappingType::DISTRIBUTED:
            return get_core_with_distributed_gapping(core, gapLength, numberDistributedGaps).get_gapping();
            break;
        default:
            throw GapException("Unknown type of gap, options are {GROUND, SPACER, RESIDUAL, DISTRIBUTED}");
    }
}

double MagnetizingInductance::calculate_turns_for_gap(
    Core& core,
    double targetInductance,
    double temperature,
    double frequency) 
{
    OpenMagnetics::InitialPermeability initialPermeability;
    ReluctanceModels reluctanceModelEnum;
    from_json(_models["gapReluctance"], reluctanceModelEnum);
    auto reluctanceModel = OpenMagnetics::ReluctanceModel::factory(reluctanceModelEnum);
    
    double currentInitialPermeability = initialPermeability.get_initial_permeability(
        core.resolve_material(), temperature, std::nullopt, frequency);
    
    auto magnetizingInductanceOutput = reluctanceModel->get_core_reluctance(core, currentInitialPermeability);
    double totalReluctance = magnetizingInductanceOutput.get_core_reluctance();
    
    double turns = sqrt(targetInductance * totalReluctance);
    return std::max(1.0, std::round(turns));
}

double MagnetizingInductance::calculate_flux_density_peak(
    Core& core,
    double numberTurns,
    double peakCurrent,
    double temperature,
    double frequency) 
{
    OpenMagnetics::InitialPermeability initialPermeability;
    ReluctanceModels reluctanceModelEnum;
    from_json(_models["gapReluctance"], reluctanceModelEnum);
    auto reluctanceModel = OpenMagnetics::ReluctanceModel::factory(reluctanceModelEnum);
    
    double currentInitialPermeability = initialPermeability.get_initial_permeability(
        core.resolve_material(), temperature, std::nullopt, frequency);
    
    auto magnetizingInductanceOutput = reluctanceModel->get_core_reluctance(core, currentInitialPermeability);
    double totalReluctance = magnetizingInductanceOutput.get_core_reluctance();
    double effectiveArea = core.get_processed_description()->get_effective_parameters().get_effective_area();
    
    // B = Φ / A = (N * I / R) / A
    double magneticFlux = numberTurns * peakCurrent / totalReluctance;
    double bPeak = magneticFlux / effectiveArea;
    
    return bPeak;
}

double MagnetizingInductance::calculate_flux_density_peak_from_voltage(
    Core& core,
    double numberTurns,
    double voltagePeak,
    double frequency) 
{
    double effectiveArea = core.get_processed_description()->get_effective_parameters().get_effective_area();
    
    // Faraday's Law: V = N * Ae * dB/dt
    // For sinusoidal: V_peak = N * Ae * ω * B_peak
    // Therefore: B_peak = V_peak / (N * Ae * ω)
    double omega = 2 * std::numbers::pi * frequency;
    
    if (numberTurns <= 0 || effectiveArea <= 0 || omega <= 0) {
        return 0.0;
    }
    
    double bPeak = voltagePeak / (numberTurns * effectiveArea * omega);
    return bPeak;
}

double MagnetizingInductance::calculate_flux_density_peak_from_volt_seconds(
    Core& core,
    double numberTurns,
    double maxVoltSeconds)
{
    double effectiveArea = core.get_processed_description()->get_effective_parameters().get_effective_area();
    if (numberTurns <= 0 || effectiveArea <= 0 || maxVoltSeconds <= 0) {
        return 0.0;
    }
    // Faraday's Law: V = N · A_e · dB/dt  →  B_peak = λ_pk / (N · A_e), λ_pk = half the peak-to-peak of ∫V dt.
    // Works for arbitrary waveforms (DAB square, CLLLC trapezoid, ...);
    // does NOT assume sinusoidal.
    return maxVoltSeconds / (numberTurns * effectiveArea);
}

double MagnetizingInductance::calculate_turns_from_volt_seconds_and_max_flux_density(
    Core& core,
    double maxVoltSeconds,
    double maxFluxDensity)
{
    double effectiveArea = core.get_processed_description()->get_effective_parameters().get_effective_area();
    if (effectiveArea <= 0 || maxFluxDensity <= 0 || maxVoltSeconds <= 0) {
        return 0.0;
    }
    // Inverse of B_peak = V·s / (N · A_e): N_min = ceil(V·s / (B · A_e)).
    return std::max(1.0, std::ceil(maxVoltSeconds / (maxFluxDensity * effectiveArea)));
}

double MagnetizingInductance::calculate_turns_from_voltage_and_max_flux_density(
    Core& core,
    double voltagePeak,
    double frequency,
    double maxFluxDensity)
{
    double effectiveArea = core.get_processed_description()->get_effective_parameters().get_effective_area();
    
    // From Faraday's Law: B_peak = V_peak / (N * Ae * ω)
    // Therefore: N = V_peak / (Ae * ω * B_max)
    double omega = 2 * std::numbers::pi * frequency;
    
    if (effectiveArea <= 0 || omega <= 0 || maxFluxDensity <= 0) {
        return 1.0;
    }
    
    double turns = voltagePeak / (effectiveArea * omega * maxFluxDensity);
    return std::max(1.0, std::ceil(turns));
}

std::pair<double, double> MagnetizingInductance::calculate_optimal_gap_and_turns(
    const Core& core,
    Inputs* inputs,
    double maxFluxDensity,
    double peakCurrent) 
{
    RequiredTurnsRatiosScope requiredTurnsRatiosScope(*this, *inputs);
    auto constants = OpenMagnetics::Constants();
    double targetInductance = resolve_dimensional_values(
        inputs->get_design_requirements().get_magnetizing_inductance(), 
        DimensionalValues::NOMINAL);
    
    double temperature = Defaults().ambientTemperature;
    double frequency = Defaults().coreAdviserFrequencyReference;
    if (inputs->get_operating_points().size() > 0) {
        temperature = inputs->get_operating_point(0).get_conditions().get_ambient_temperature();
        frequency = inputs->get_operating_point(0).get_excitations_per_winding()[0].get_frequency();
    }
    
    // Create a mutable copy for processing
    Core tempCore = core;
    if (!tempCore.get_processed_description()) {
        tempCore.process_data();
    }
    
    double effectiveArea = tempCore.get_processed_description()->get_effective_parameters().get_effective_area();
    
    // Step 1: Calculate minimum turns from saturation constraint
    // B_max = L * I_peak / (N * A)  =>  N_min = L * I_peak / (B_max * A)
    double turnsFromSaturation = (targetInductance * peakCurrent) / (maxFluxDensity * effectiveArea);
    double minTurns = std::max(1.0, std::ceil(turnsFromSaturation));
    
    // Step 2: Calculate required reluctance for these turns
    // L = N² / R  =>  R = N² / L
    double requiredReluctance = (minTurns * minTurns) / targetInductance;
    
    // Step 3: Get core reluctance (ungapped) to determine needed gap reluctance
    OpenMagnetics::InitialPermeability initialPermeability;
    ReluctanceModels reluctanceModelEnum;
    from_json(_models["gapReluctance"], reluctanceModelEnum);
    auto reluctanceModel = OpenMagnetics::ReluctanceModel::factory(reluctanceModelEnum);
    
    double currentInitialPermeability = initialPermeability.get_initial_permeability(
        tempCore.resolve_material(), temperature, std::nullopt, frequency);
    
    // Core reluctance from the reluctance model (ABT #1766: one value for every caller)
    double coreReluctance = reluctanceModel->get_ungapped_core_reluctance(tempCore, currentInitialPermeability);
    
    // Step 4: Calculate needed gap reluctance
    double neededGapReluctance = requiredReluctance - coreReluctance;
    
    if (neededGapReluctance <= 0) {
        // No gap needed - core reluctance alone is enough
        // But verify saturation constraint is met
        double actualTurns = sqrt(targetInductance * coreReluctance);
        return {0.0, std::max(1.0, std::round(actualTurns))};
    }
    
    // Step 5: Calculate gap length from gap reluctance
    // R_gap = g / (μ₀ * A_gap)  =>  g = R_gap * μ₀ * A_gap
    // Note: This is simplified - doesn't account for fringing
    double gapArea = tempCore.get_processed_description()->get_columns()[0].get_area();
    double gapLength = neededGapReluctance * constants.vacuumPermeability * gapArea;
    
    // Step 6: Validate gap is practical
    double columnWidth = tempCore.get_columns()[0].get_width();
    double maxGap = 0.4 * columnWidth;  // 40% of column width max
    double minGap = constants.residualGap;
    
    if (gapLength > maxGap) {
        // Gap too large - core is too small for this application
        return {-1.0, -1.0};
    }
    
    gapLength = std::max(minGap, gapLength);
    
    // Step 7: Refine turns with actual gap (accounts for fringing via reluctance model)
    Core gappedCore = tempCore;
    gappedCore.set_ground_gapping(gapLength);
    gappedCore.process_gap_or_throw();
    
    double finalTurns = calculate_turns_for_gap(gappedCore, targetInductance, temperature, frequency);
    
    // Step 8: Verify saturation constraint with final values
    double finalBpeak = calculate_flux_density_peak(gappedCore, finalTurns, peakCurrent, temperature, frequency);
    
    if (finalBpeak > maxFluxDensity * 1.05) {  // Allow 5% tolerance
        // Need to increase turns to reduce B
        finalTurns = std::ceil((targetInductance * peakCurrent) / (maxFluxDensity * effectiveArea));
        // Recalculate gap for new turns
        double newRequiredReluctance = (finalTurns * finalTurns) / targetInductance;
        double newNeededGapReluctance = newRequiredReluctance - coreReluctance;
        if (newNeededGapReluctance > 0) {
            gapLength = newNeededGapReluctance * constants.vacuumPermeability * gapArea;
            gapLength = std::min(maxGap, std::max(minGap, gapLength));
        }
    }
    
    return {gapLength, finalTurns};
}

} // namespace OpenMagnetics
