#include <exception>
#include <atomic>
#include <thread>
#include <locale>
#include <sstream>
#include <limits>
#include "support/Utils.h"
#include "Defaults.h"
#include "processors/CircuitSimulatorInterface.h"
#include "processors/CircuitSimulatorExporterHelpers.h"
#include "processors/Inputs.h"
#include "processors/WaveformProcessor.h"
#include "physical_models/WindingOhmicLosses.h"
#include "physical_models/LeakageInductance.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/WindingLosses.h"
#include "processors/Sweeper.h"
#include "support/Settings.h"
#include <filesystem>
#include <ctime>
// levmar.h removed - using Eigen LevenbergMarquardt
#include <float.h>
#include "support/Exceptions.h"
#include "physical_models/CoreLosses.h"
#include "physical_models/InitialPermeability.h"
#include "physical_models/ComplexPermeability.h"
#include "physical_models/Impedance.h"
#include "physical_models/StrayCapacitance.h"
#include <cmath>
#include <numbers>
#include <magic_enum.hpp>

namespace OpenMagnetics {

// Extract saturation parameters from a magnetic component
SaturationParameters get_saturation_parameters(const Magnetic& magnetic, double temperature) {
    SaturationParameters params;
    params.valid = false;
    params.Isat = 0;

    try {
        auto core = magnetic.get_core();
        auto coil = magnetic.get_coil();
        
        // Get saturation flux density
        params.Bsat = core.get_magnetic_flux_density_saturation(temperature, true);
        
        // Get initial permeability
        params.mu_r = core.get_initial_permeability(temperature);
        
        // Get effective parameters
        params.Ae = core.get_effective_area();
        params.le = core.get_effective_length();
        
        // Get primary turns
        params.primaryTurns = coil.get_functional_description()[0].get_number_turns();
        
        // Get magnetizing inductance
        params.Lmag = resolve_dimensional_values(
            MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(magnetic)
                .get_magnetizing_inductance());
        
        // Saturation current comes from the authoritative physical model
        // (Magnetic::calculate_saturation_current = gapped B_sat*N*A_e/L), NOT a
        // formula reimplemented here -- that is what drifted and produced the
        // ungapped, ~10x too-low I_sat in ABT #40. proportion=true matches the
        // proportioned B_sat used above and by the model internally. A mutable
        // copy is needed because calculate_saturation_current uses the mutable
        // core/coil accessors.
        if (params.Bsat > 0 && params.mu_r > 0 && params.Ae > 0 &&
            params.le > 0 && params.primaryTurns > 0 && params.Lmag > 0) {
            Magnetic mutableMagnetic = magnetic;
            params.Isat = mutableMagnetic.calculate_saturation_current(temperature, true);
            params.valid = params.Isat > 0;
        }
    } catch (const std::exception& e) {
        // Silently exporting a LINEAR inductor when saturation was requested hid
        // real data/model failures. Surface them instead.
        throw std::runtime_error(std::string("get_saturation_parameters failed (saturation modeling was requested): ") + e.what());
    }

    return params;
}

template<typename T> std::vector<T> convolution_valid(std::vector<T> const &f, std::vector<T> const &g) {
    int const nf = f.size();
    int const ng = g.size();
    std::vector<T> const &min_v = (nf < ng)? f : g;
    std::vector<T> const &max_v = (nf < ng)? g : f;
    int const n  = std::max(nf, ng) - std::min(nf, ng) + 1;
    std::vector<T> out(n, T());
    for(auto i(0); i < n; ++i) {
        for(int j(min_v.size() - 1), k(i); j >= 0; --j) {
            out[i] += min_v[j] * max_v[k];
            ++k;
        }
    }
    return out;
}

std::string to_string(double d, size_t precision) {
    std::ostringstream out;
    out.precision(precision);
    out << std::fixed << d;
    return out.str();
}

// Shortest decimal that reads back as the same double: max_digits10 significant digits
// (C++ [numeric.limits.members]; IEEE 754-2008 §5.12.2). Used for coupling coefficients, whose
// distance from 1 is the leakage: a fixed 6- or 12-decimal print rounds a k of 0.9999996 to
// exactly 1, a singular coupling, where the double itself is strictly below 1.
std::string to_string_round_trip(double d) {
    std::ostringstream out;
    out.precision(std::numeric_limits<double>::max_digits10);
    out << d;
    return out.str();
}

// An element value (R, L, C, a source gain, a parameter of an emitted expression) printed with `significantDigits`
// SIGNIFICANT digits (ABT #2522, Alf's decision of 2026-11-29). The fixed-decimal print above (std::fixed, 12
// decimals) kept a number's absolute resolution, not its relative one: it wrote the 2.034e-11 F capacitor of a
// Rosano RLC stage as 0.000000000020 (2.0e-11, two digits) and 15 elements of the 125 exported designs as an exact 0
// (e.g. a 3e-14 H cell inductor), which is a different network. 12 significant digits (elementSignificantDigits)
// round every element by at most 5e-12 relative, whatever its magnitude: far below what a simulator resolves and
// below the export's own tolerances (10 % on R_s, 5 % on L), while the numbers stay readable. The ngspice and LTspice
// exporters print their elements with it; NL5 and SIMBA with the same digits positionally (below).
std::string to_string_significant(double d, int significantDigits) {
    std::ostringstream out;
    out.precision(significantDigits);
    out << d;
    return out.str();
}

// The same significant digits in positional notation (no exponent): for the NL5 and SIMBA files, whose values were
// always written positionally (std::fixed), so their readers see the syntax they already accept, only with as many
// decimals as the magnitude needs (2.034e-11 -> 0.0000000000203396006751).
std::string to_string_significant_positional(double d, int significantDigits) {
    if (!std::isfinite(d)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "An element value " + std::to_string(d) + " cannot be written");
    }
    int decimals = 0;
    if (d != 0) {
        decimals = std::max(0, significantDigits - 1 - static_cast<int>(std::floor(std::log10(std::fabs(d)))));
    }
    std::ostringstream out;
    out.precision(decimals);
    out << std::fixed << d;
    return out.str();
}

std::vector<std::string> to_string(std::vector<double> v, size_t precision=12) {
    std::vector<std::string> s;
    for (auto d : v){
        s.push_back(to_string_significant(d, static_cast<int>(precision)));
    }
    return s;
}

CircuitSimulatorExporter::CircuitSimulatorExporter(CircuitSimulatorExporterModels program) {
    _model = CircuitSimulatorExporterModel::factory(program);
}

CircuitSimulatorExporter::CircuitSimulatorExporter() {
    _model = CircuitSimulatorExporterModel::factory(CircuitSimulatorExporterModels::SIMBA);
}

double CircuitSimulatorExporter::analytical_model(double x[], double frequency) {
    return x[0] + x[1] * sqrt(frequency) + x[2] * frequency; 
}

void CircuitSimulatorExporter::analytical_func(double *p, double *x, int m, int n, void *data) {
    double* frequencies = static_cast <double*> (data);
    for(int i=0; i<n; ++i) {
        x[i]=analytical_model(p, frequencies[i]);
    }
}

// (a + ib) / (c + id) exactly as libgcc's __divdc3 computes it (GCC 12+ libgcc2.c; the toolchain here is GCC 14), which is
// what std::complex<double> division compiles to (ABT #2522, Alf's decision 2026-11-28: same bits, no library call; the
// core-network fit spends over half its time in parallel()). Compiled without FP contraction: the TU builds with
// -ffp-contract=fast under -march=native, and an FMA in c * ratio + d would change the last bit against libgcc's
// (land/a16/div/fuzz.cpp: 40 M divisions and 20 M parallel() calls bit-identical to the std::complex path).
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
static inline std::complex<double> libgcc_complex_division(double a, double b, double c, double d) {
    constexpr double RBIG = DBL_MAX / 2;
    constexpr double RMIN = DBL_MIN;
    constexpr double RMIN2 = DBL_EPSILON;
    constexpr double RMINSCAL = 1 / DBL_EPSILON;
    constexpr double RMAX2 = RBIG * RMIN2;
    double denom, ratio, x, y;
    if (std::fabs(c) < std::fabs(d)) {
        if (std::fabs(d) >= RBIG) { a = a / 2; b = b / 2; c = c / 2; d = d / 2; }
        if (std::fabs(d) < RMIN2) { a = a * RMINSCAL; b = b * RMINSCAL; c = c * RMINSCAL; d = d * RMINSCAL; }
        else if (((std::fabs(a) < RMIN) && (std::fabs(b) < RMAX2) && (std::fabs(d) < RMAX2)) ||
                 ((std::fabs(b) < RMIN) && (std::fabs(a) < RMAX2) && (std::fabs(d) < RMAX2))) {
            a = a * RMINSCAL; b = b * RMINSCAL; c = c * RMINSCAL; d = d * RMINSCAL;
        }
        ratio = c / d;
        denom = (c * ratio) + d;
        if (std::fabs(ratio) > RMIN) { x = ((a * ratio) + b) / denom; y = ((b * ratio) - a) / denom; }
        else { x = ((c * (a / d)) + b) / denom; y = ((c * (b / d)) - a) / denom; }
    }
    else {
        if (std::fabs(c) >= RBIG) { a = a / 2; b = b / 2; c = c / 2; d = d / 2; }
        if (std::fabs(c) < RMIN2) { a = a * RMINSCAL; b = b * RMINSCAL; c = c * RMINSCAL; d = d * RMINSCAL; }
        else if (((std::fabs(a) < RMIN) && (std::fabs(b) < RMAX2) && (std::fabs(c) < RMAX2)) ||
                 ((std::fabs(b) < RMIN) && (std::fabs(a) < RMAX2) && (std::fabs(c) < RMAX2))) {
            a = a * RMINSCAL; b = b * RMINSCAL; c = c * RMINSCAL; d = d * RMINSCAL;
        }
        ratio = d / c;
        denom = (d * ratio) + c;
        if (std::fabs(ratio) > RMIN) { x = ((b * ratio) + a) / denom; y = (b - (a * ratio)) / denom; }
        else { x = (a + (d * (b / c))) / denom; y = (b - (d * (a / c))) / denom; }
    }
    if (std::isnan(x) && std::isnan(y)) {
        if (c == 0.0 && d == 0.0 && (!std::isnan(a) || !std::isnan(b))) {
            x = std::copysign(INFINITY, c) * a;
            y = std::copysign(INFINITY, c) * b;
        }
        else if ((std::isinf(a) || std::isinf(b)) && std::isfinite(c) && std::isfinite(d)) {
            a = std::copysign(std::isinf(a) ? 1 : 0, a);
            b = std::copysign(std::isinf(b) ? 1 : 0, b);
            x = INFINITY * (a * c + b * d);
            y = INFINITY * (b * c - a * d);
        }
        else if ((std::isinf(c) || std::isinf(d)) && std::isfinite(a) && std::isfinite(b)) {
            c = std::copysign(std::isinf(c) ? 1 : 0, c);
            d = std::copysign(std::isinf(d) ? 1 : 0, d);
            x = 0.0 * (a * c + b * d);
            y = 0.0 * (b * c - a * d);
        }
    }
    return {x, y};
}
#pragma GCC pop_options

std::complex<double> parallel(std::complex<double> z0, std::complex<double> z1) {
    auto inverse0 = libgcc_complex_division(1.0, 0.0, z0.real(), z0.imag());
    auto inverse1 = libgcc_complex_division(1.0, 0.0, z1.real(), z1.imag());
    auto sum = inverse0 + inverse1;
    return libgcc_complex_division(1.0, 0.0, sum.real(), sum.imag());
}

double CircuitSimulatorExporter::ladder_model(double x[], double frequency, double dcResistance) {
    double w = 2 * std::numbers::pi * frequency;
    auto R0 = std::complex<double>(dcResistance);
    auto R1 = std::complex<double>(x[0], 0);
    auto L1 = std::complex<double>(0, w * x[1]);
    auto R2 = std::complex<double>(x[2], 0);
    auto L2 = std::complex<double>(0, w * x[3]);
    auto R3 = std::complex<double>(x[4], 0);
    auto L3 = std::complex<double>(0, w * x[5]);
    auto R4 = std::complex<double>(x[6], 0);
    auto L4 = std::complex<double>(0, w * x[7]);
    auto R5 = std::complex<double>(x[8], 0);
    auto L5 = std::complex<double>(0, w * x[9]);

    // FIXED: Removed overly tight x[1] > 1e-7 constraint
    // FIXED: Return large penalty instead of 0 to guide optimizer
    for(int i=0; i<10; ++i) {
        if (x[i] < 0) {
            return 1e30;  // Large penalty value instead of 0
        }
    }
    // Reject ladder stages whose L/R SETTLING TIME is too long for a transient
    // sim to reach steady state. levmar can otherwise fit a physically-absurd
    // inductor (e.g. ~10 mH with a ~19 Ω stage -> ~550 µs settling) that shapes
    // the broadband curve on average but never settles in the transient regulate
    // window, so pin/efficiency are grossly mismeasured (a 50 W transformer read
    // as ~150 W, 24.7% "efficiency"). The bound is the physical quantity that
    // caused the bug — the AC-resistance dynamics of a switching magnetic settle
    // within a handful of switching periods (<<100 µs); a stage slower than that
    // is a fit artifact, not physics. The operating-band resistance is unchanged.
    // See abt #71.
    const double maxSettlingTime = 1e-4;  // 100 µs: >> a few switching periods
    for (int k = 0; k < 10; k += 2) {
        const double R = x[k];
        const double L = x[k + 1];
        if (R > 0.0 && L / R > maxSettlingTime) {
            return 1e30;
        }
    }

    return (R0 + parallel(L1, R1 + parallel(L2, R2 + parallel(L3, R3 + parallel(L4, R4 + parallel(L5, R5)))))).real();
}

void CircuitSimulatorExporter::ladder_func(double *p, double *x, int m, int n, void *data) {
    double* dcResistanceAndFrequencies = static_cast <double*> (data);
    double dcResistance = dcResistanceAndFrequencies[0];

    for(int i=0; i<n; ++i)
        x[i]=ladder_model(p, dcResistanceAndFrequencies[i + 1], dcResistance);
}


double CircuitSimulatorExporter::core_ladder_model(double x[], double frequency, double dcResistance) {
    double w = 2 * std::numbers::pi * frequency;
    auto R0 = std::complex<double>(dcResistance);
    auto R1 = std::complex<double>(x[0], 0);
    auto L1 = std::complex<double>(0, w * x[1]);
    auto R2 = std::complex<double>(x[2], 0);
    auto L2 = std::complex<double>(0, w * x[3]);
    auto R3 = std::complex<double>(x[4], 0);
    auto L3 = std::complex<double>(0, w * x[5]);

    // FIXED: Return large penalty instead of 0 to guide optimizer correctly
    for(int i=0; i<6; ++i) {
        if (x[i] < 0) {
            return 1e30;  // Large penalty value instead of 0
        }
    }

    return (R0 + parallel(L1, R1 + parallel(L2, R2 + parallel(L3, R3)))).real();
}

void CircuitSimulatorExporter::core_ladder_func(double *p, double *x, int m, int n, void *data) {
    double* dcResistanceAndFrequencies = static_cast <double*> (data);
    double dcResistance = dcResistanceAndFrequencies[0];

    for(int i=0; i<n; ++i)
        x[i]=core_ladder_model(p, dcResistanceAndFrequencies[i + 1], dcResistance);
}

// Rosano model: R + (L||R) + (L||(R + 1/sC)) — three series stages
// Stage 1 (R):   R1 — pure DC loss floor
// Stage 2 (RL):  L1 || R2 — at DC L shorts→0, at high freq→R2
// Stage 3 (RLC): L2 || (R3 + 1/(sC1)) — adds C for fitting flexibility
// x[0]=R1, x[1]=R2, x[2]=L1, x[3]=R3, x[4]=L2, x[5]=C1
double CircuitSimulatorExporter::core_rosano_model(double x[], double frequency) {
    for (int i = 0; i < 6; ++i) {
        if (x[i] <= 0) {
            return 1e30;
        }
    }

    double w = 2 * std::numbers::pi * frequency;

    // Stage 1: pure R
    auto Z1 = std::complex<double>(x[0], 0);

    // Stage 2: L1 || R2
    auto L1 = std::complex<double>(0, w * x[2]);
    auto R2 = std::complex<double>(x[1], 0);
    auto Z2 = parallel(L1, R2);

    // Stage 3: L2 || (R3 + 1/(jωC1))
    auto L2 = std::complex<double>(0, w * x[4]);
    auto R3plusC = std::complex<double>(x[3], -1.0 / (w * x[5]));
    auto Z3 = parallel(L2, R3plusC);

    // Three stages in series
    return (Z1 + Z2 + Z3).real();
}

// Fitting function in log space for better convergence across wide dynamic range
void CircuitSimulatorExporter::core_rosano_func(double *p, double *x, int m, int n, void *data) {
    double* frequencies = static_cast<double*>(data);

    for (int i = 0; i < n; ++i) {
        double val = core_rosano_model(p, frequencies[i]);
        x[i] = (val > 0) ? std::log(val) : -50.0;
    }
}

// Rosano winding model: Z = Rdc + sum_k(Rk || jwLk)
// Each stage is a resistor in parallel with an inductor, chained in series.
// At DC: all L short → Z = Rdc. At high freq: all L open → Z = Rdc + ΣRk.
// coefficients: [R1, L1, R2, L2, ..., R6, L6]  (12 unknowns, 6 stages)
// Rdc is passed separately (pinned to measured DC resistance, not a fitting parameter).
double CircuitSimulatorExporter::winding_rosano_model(double x[], double frequency, double dcResistance) {
    const int nStages = 6;
    for (int i = 0; i < 2 * nStages; ++i)
        if (x[i] <= 0) return 1e30;

    double w = 2 * std::numbers::pi * frequency;
    auto Z = std::complex<double>(dcResistance, 0);
    for (int k = 0; k < nStages; ++k) {
        auto Rk = std::complex<double>(x[2 * k], 0);
        auto Lk = std::complex<double>(0, w * x[2 * k + 1]);
        Z += parallel(Rk, Lk);
    }
    return Z.real();
}

// Fitting function in log space for uniform relative error across wide dynamic range
void CircuitSimulatorExporter::winding_rosano_func(double *p, double *x, int m, int n, void *data) {
    double* dcResistanceAndFrequencies = static_cast<double*>(data);
    double dcResistance = dcResistanceAndFrequencies[0];
    for (int i = 0; i < n; ++i) {
        double val = winding_rosano_model(p, dcResistanceAndFrequencies[i + 1], dcResistance);
        x[i] = (val > 0) ? std::log(val) : -50.0;
    }
}

// Rosano RLC winding model: Z = Rdc + sum_{k=0}^{nRL-1}(Rk || jwLk) + (Rn || (jwLn + 1/(jwCn)))
// Extended model with one RLC stage for better high-frequency fitting.
// nStages: total number of stages
// nRLCStages: number of RLC stages (1 = one RLC stage at the end, 0 = all RL stages)
// coefficients layout:
//   - If nRLCStages=0: [R1, L1, R2, L2, ..., Rn, Ln] (2*nStages params)
//   - If nRLCStages=1: [R1, L1, ..., R(n-1), L(n-1), Rn, Ln, Cn] (2*nStages+1 params)
// Rdc is passed separately.
double CircuitSimulatorExporter::winding_rosano_rlc_model(double x[], int nStages, int nRLCStages, double frequency, double dcResistance) {
    if (nStages < 1) return dcResistance;
    if (nRLCStages < 0) nRLCStages = 0;
    if (nRLCStages > 1) nRLCStages = 1;

    int nRLStages = nStages - nRLCStages;
    int nParams = 2 * nRLStages + 3 * nRLCStages;

    for (int i = 0; i < nParams; ++i)
        if (x[i] <= 0) return 1e30;

    double w = 2 * std::numbers::pi * frequency;
    auto Z = std::complex<double>(dcResistance, 0);

    for (int k = 0; k < nRLStages; ++k) {
        auto Rk = std::complex<double>(x[2 * k], 0);
        auto Lk = std::complex<double>(0, w * x[2 * k + 1]);
        Z += parallel(Rk, Lk);
    }

    if (nRLCStages > 0) {
        int rlcBase = 2 * nRLStages;
        double R_n = x[rlcBase];
        double L_n = x[rlcBase + 1];
        double C_n = x[rlcBase + 2];

        auto R_branch = std::complex<double>(R_n, 0);
        auto LC_series = std::complex<double>(0, w * L_n - 1.0 / (w * C_n));
        Z += parallel(R_branch, LC_series);
    }

    return Z.real();
}

typedef struct {
    double* dcResistanceAndFrequencies;
    int nStages;
    int nRLCStages;
} WindingRosanoRLCFitData;

void CircuitSimulatorExporter::winding_rosano_rlc_func(double *p, double *x, int m, int n, void *data) {
    auto* fitData = static_cast<WindingRosanoRLCFitData*>(data);
    double dcResistance = fitData->dcResistanceAndFrequencies[0];

    for (int i = 0; i < n; ++i) {
        double val = CircuitSimulatorExporter::winding_rosano_rlc_model(p, fitData->nStages, fitData->nRLCStages,
                                               fitData->dcResistanceAndFrequencies[i + 1], dcResistance);
        x[i] = (val > 0) ? std::log(val) : -50.0;
    }
}

std::vector<std::vector<double>> calculate_ac_resistance_coefficients_per_winding_rosano(Magnetic magnetic, double temperature, bool useRLCStages) {
    const size_t nStages = 6;
    const size_t numberUnknownsRL = 2 * nStages;       // [R1,L1, R2,L2, ..., R6,L6]
    const size_t numberUnknownsRLC = 2 * nStages + 1;  // [R1,L1, ..., R5,L5, R6,L6,C6] - one RLC stage
    const size_t numberElements = 40;
    const size_t numberElementsPlusOne = numberElements + 1;
    double startingFrequency = 0.1;
    double endingFrequency = 10000000;
    endingFrequency = CircuitSimulatorExporter::capped_sweep_stop(magnetic, startingFrequency, endingFrequency);  // ABT #2522: never past the material's data
    auto coil = magnetic.get_coil();

    std::vector<std::vector<double>> acResistanceCoefficientsPerWinding;
    auto windingAcResistanceCurves = Sweeper::sweep_winding_resistances_over_frequency(magnetic, startingFrequency, endingFrequency, numberElements, temperature);
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        const Curve2D& windingAcResistanceData = windingAcResistanceCurves[windingIndex];
        auto frequenciesVector = windingAcResistanceData.get_x_points();
        auto valuePoints = windingAcResistanceData.get_y_points();

        double acResistances[numberElements];
        size_t numPoints = std::min(valuePoints.size(), numberElements);
        for (size_t index = 0; index < numPoints; ++index)
            acResistances[index] = valuePoints[index];

        // Pack [Rdc, f0, f1, ...] into data array for fitting function
        double logAcResistances[numberElements];
        double dcResistanceAndFrequencies[numberElementsPlusOne];
        double Rdc = acResistances[0];
        dcResistanceAndFrequencies[0] = Rdc;
        size_t numFreqs = std::min(frequenciesVector.size(), numberElements);
        for (size_t index = 0; index < numFreqs; ++index) {
            dcResistanceAndFrequencies[index + 1] = frequenciesVector[index];
            logAcResistances[index] = std::log(acResistances[index]);
        }

        double Rmax = *std::max_element(valuePoints.begin(), valuePoints.begin() + numPoints);
        double fStart = frequenciesVector.front();
        double fEnd = frequenciesVector.back();

        double bestError = DBL_MAX;
        std::vector<double> bestCoeffs;
        bool bestUseRLC = false;

        // Grid search over rScale and fScale for physics-informed initialization
        double rScales[] = {0.5, 1.0, 2.0, 5.0};
        double fScales[] = {0.3, 1.0, 3.0};

        // First fit RL-only model (standard Rosano)
        for (double rScale : rScales) {
            if (bestError < 0.02) break;
            for (double fScale : fScales) {
                if (bestError < 0.02) break;

                double coefficients[numberUnknownsRL];
                double Rrange = std::max(Rmax - Rdc, Rdc * 0.1) * rScale;

                // Distribute 6 transition frequencies geometrically across [fStart, fEnd]
                for (size_t k = 0; k < nStages; ++k) {
                    double fk = fStart * std::pow(fEnd / fStart, (k + 0.5) / static_cast<double>(nStages)) * fScale;
                    double wk = 2 * std::numbers::pi * fk;
                    double Rk = Rrange / static_cast<double>(nStages);
                    coefficients[2 * k]     = std::max(Rk, 1e-9);
                    coefficients[2 * k + 1] = std::max(Rk / wk, 1e-15);
                }

                double opts[5] = {1e-3, 1e-25, 1e-25, 1e-25, 1e-19};
                double info[10];
                eigen_levmar_dif(CircuitSimulatorExporter::winding_rosano_func, coefficients,
                                 logAcResistances, numberUnknownsRL, numberElements,
                                 10000, opts, info, nullptr, nullptr,
                                 static_cast<void*>(&dcResistanceAndFrequencies));

                bool allPositive = true;
                for (size_t i = 0; i < numberUnknownsRL; ++i)
                    if (coefficients[i] <= 0) { allPositive = false; break; }
                if (!allPositive) continue;

                double errorAverage = 0;
                for (size_t index = 0; index < numFreqs; ++index) {
                    double modeled = CircuitSimulatorExporter::winding_rosano_model(
                        coefficients, frequenciesVector[index], Rdc);
                    double error = fabs(valuePoints[index] - modeled) / valuePoints[index];
                    errorAverage += error;
                }
                errorAverage /= numFreqs;

                if (errorAverage < bestError) {
                    bestError = errorAverage;
                    bestCoeffs = std::vector<double>(coefficients, coefficients + numberUnknownsRL);
                    bestUseRLC = false;
                }
            }
        }

        // Optionally fit RLC model for better high-frequency accuracy
        if (useRLCStages && bestError > 0.01) {  // Only try RLC if RL fit isn't excellent
            WindingRosanoRLCFitData rlcFitData;
            rlcFitData.dcResistanceAndFrequencies = dcResistanceAndFrequencies;
            rlcFitData.nStages = static_cast<int>(nStages);
            rlcFitData.nRLCStages = 1;

            for (double rScale : rScales) {
                if (bestError < 0.01) break;
                for (double fScale : fScales) {
                    if (bestError < 0.01) break;

                    double coefficients[numberUnknownsRLC];
                    double Rrange = std::max(Rmax - Rdc, Rdc * 0.1) * rScale;

                    // 5 RL stages + 1 RLC stage
                    for (size_t k = 0; k < nStages - 1; ++k) {
                        double fk = fStart * std::pow(fEnd / fStart, (k + 0.5) / static_cast<double>(nStages)) * fScale;
                        double wk = 2 * std::numbers::pi * fk;
                        double Rk = Rrange / static_cast<double>(nStages);
                        coefficients[2 * k]     = std::max(Rk, 1e-9);
                        coefficients[2 * k + 1] = std::max(Rk / wk, 1e-15);
                    }
                    // Last stage (RLC)
                    double fk_last = fStart * std::pow(fEnd / fStart, (nStages - 0.5) / static_cast<double>(nStages)) * fScale;
                    double wk_last = 2 * std::numbers::pi * fk_last;
                    double Rk_last = Rrange / static_cast<double>(nStages);
                    int rlcBase = 2 * (nStages - 1);
                    coefficients[rlcBase]     = std::max(Rk_last, 1e-9);
                    coefficients[rlcBase + 1] = std::max(Rk_last / wk_last, 1e-15);
                    coefficients[rlcBase + 2] = std::max(1.0 / (wk_last * Rk_last), 1e-18);

                    double opts[5] = {1e-3, 1e-25, 1e-25, 1e-25, 1e-19};
                    double info[10];
                    eigen_levmar_dif(CircuitSimulatorExporter::winding_rosano_rlc_func, coefficients,
                                     logAcResistances, numberUnknownsRLC, numberElements,
                                     10000, opts, info, nullptr, nullptr,
                                     static_cast<void*>(&rlcFitData));

                    bool allPositive = true;
                    for (size_t i = 0; i < numberUnknownsRLC; ++i)
                        if (coefficients[i] <= 0) { allPositive = false; break; }
                    if (!allPositive) continue;

                    double errorAverage = 0;
                    for (size_t index = 0; index < numFreqs; ++index) {
                        double modeled = CircuitSimulatorExporter::winding_rosano_rlc_model(
                            coefficients, static_cast<int>(nStages), 1, frequenciesVector[index], Rdc);
                        double error = fabs(valuePoints[index] - modeled) / valuePoints[index];
                        errorAverage += error;
                    }
                    errorAverage /= numFreqs;

                    // Only use RLC if it improves error by at least 20%
                    if (errorAverage < bestError * 0.8) {
                        bestError = errorAverage;
                        bestCoeffs = std::vector<double>(coefficients, coefficients + numberUnknownsRLC);
                        bestUseRLC = true;
                    }
                }
            }
        }

        // Append marker flag indicating which model was used. If the fit failed
        // entirely, keep the vector EMPTY so exporters can detect it and fall
        // back to Rdc-only (a lone marker used to defeat their empty() checks,
        // producing a netlist with no path between P+ and the magnetizing node).
        if (!bestCoeffs.empty()) {
            bestCoeffs.push_back(bestUseRLC ? 1.0 : 0.0);
        }

        acResistanceCoefficientsPerWinding.push_back(bestCoeffs);
    }
    return acResistanceCoefficientsPerWinding;
}

// Log-space residual of the winding ladder (ABT #2522): the AC resistance spans 2-3 decades between DC and
// 10 MHz, and an absolute residual let the HF points dominate the fit.
//
// The fit runs in unconstrained parameters (ABT #2522 round 9): stage k is R_k = exp(p_2k) and L_k = R_k * tau_k with
// tau_k = tauMax / (1 + exp(-p_2k+1)), so every trial levmar takes is a positive ladder inside ladder_model's settling
// bound (L/R <= 100 us). Fitted in R and L directly, a finite-difference probe across R < 0 or L/R > 100 us hit
// ladder_model's 1e30 wall, levmar stalled at its start, and litz windings whose resistance rises 100x below the top of
// the sweep missed it by a mean 14-30 % (the export then refused them); the same ladder fits those sweeps to < 0.01 %.
static constexpr double ladderMaximumSettlingTime = 1e-4;

static void ladder_coefficients_from_parameters(const double* parameters, double* coefficients, size_t numberStages) {
    for (size_t stage = 0; stage < numberStages; ++stage) {
        double resistance = std::exp(parameters[2 * stage]);
        double settlingTime = ladderMaximumSettlingTime / (1 + std::exp(-parameters[2 * stage + 1]));
        coefficients[2 * stage] = resistance;
        coefficients[2 * stage + 1] = resistance * settlingTime;
    }
}

// Complex impedance of the winding ladder R0 + L1 || (R1 + L2 || (R2 + ... L5 || R5)), coefficients [R1, L1, ..., R5, L5]
// as ladder_model reads them (ladder_model returns its real part).
static std::complex<double> ladder_impedance(const double* coefficients, size_t numberStages, double frequency, double dcResistance) {
    double w = 2 * std::numbers::pi * frequency;
    std::complex<double> tail(0, 0);
    bool last = true;
    for (size_t stage = numberStages; stage-- > 0;) {
        auto branch = std::complex<double>(coefficients[2 * stage], 0) + (last ? std::complex<double>(0, 0) : tail);
        tail = parallel(std::complex<double>(0, w * coefficients[2 * stage + 1]), branch);
        last = false;
    }
    return std::complex<double>(dcResistance, 0) + tail;
}

// ABT #2522 round 9f (Alf's decision 2026-11-24: "Fit Re and Im of Z"). The ladder is fitted to the real AND the
// imaginary part of the winding impedance. Re(Z) alone left the ladder degenerate: below a stage's corner its
// resistance rise is w^2 L^2 / R, so R and L could grow together along L^2/R = const (R 1e6..1e17 Ohm, L = R tau)
// with the same Re(Z), and the first rung, which carries the DC path in series with the winding, reached 156 H
// against a magnetizing inductance of 650 uH.
//
// MKF computes the winding's AC resistance R(f) but no frequency-dependent winding inductance, so the imaginary
// target is the one causality implies for that R(f). The ladder minus its DC resistor, F(s) = (Z(s) - R0)/s, is
// analytic in the right half plane, finite at DC (the series inductance) and zero at infinity (the ladder's
// resistance is finite there), so its real and imaginary parts are a Kramers-Kronig pair. With
// F(jw) = L_e(w) - j R_e(w)/w, R_e = R - R0 the resistance rise and L_e = Im(Z)/w the excess inductance:
//     L_e(w) = (2/pi) PV int_0^inf (R_e(w') - R_e(w)) / (w'^2 - w^2) dw'
// (the subtracted R_e(w) integrates to zero and removes the pole). R_e is MKF's sweep, linear in ln f between its
// points; below the sweep start it is 0 (R0 is the resistance there); ABOVE THE SWEEP TOP, where MKF's data end
// (the material cap), R_e is held at its last value: the ladder fit has no resistance there to follow, and a flat
// continuation adds no rise the data do not show. Returns L_e at each sweep frequency.
static std::vector<double> ladder_causal_excess_inductances(const std::vector<double>& frequencies, const std::vector<double>& resistances) {
    const size_t numberPoints = frequencies.size();
    const size_t substeps = 64;
    std::vector<double> omegas(numberPoints), rises(numberPoints);
    for (size_t index = 0; index < numberPoints; ++index) {
        omegas[index] = 2 * std::numbers::pi * frequencies[index];
        rises[index] = resistances[index] - resistances[0];
    }
    // Midpoints of a fine grid in ln w over the sweep: they never coincide with a sweep frequency.
    std::vector<double> gridOmegas, gridRises, gridWeights;
    for (size_t index = 0; index + 1 < numberPoints; ++index) {
        double u0 = std::log(omegas[index]);
        double u1 = std::log(omegas[index + 1]);
        double du = (u1 - u0) / substeps;
        for (size_t step = 0; step < substeps; ++step) {
            double fraction = (step + 0.5) / substeps;
            double omega = std::exp(u0 + fraction * (u1 - u0));
            gridOmegas.push_back(omega);
            gridRises.push_back(rises[index] + fraction * (rises[index + 1] - rises[index]));
            gridWeights.push_back(omega * du);  // dw' = w' du
        }
    }
    const double bottom = omegas.front();
    const double top = omegas.back();
    const double topRise = rises.back();
    std::vector<double> excessInductances(numberPoints);
    for (size_t index = 0; index < numberPoints; ++index) {
        double omega = omegas[index];
        double rise = rises[index];
        double integral = 0;
        for (size_t k = 0; k < gridOmegas.size(); ++k) {
            integral += (gridRises[k] - rise) / (gridOmegas[k] * gridOmegas[k] - omega * omega) * gridWeights[k];
        }
        // [0, bottom): R_e = 0, int_0^a dw'/(w'^2 - w^2) = ln((w - a)/(w + a)) / (2w) for w > a.
        if (omega > bottom) {
            integral += -rise * std::log((omega - bottom) / (omega + bottom)) / (2 * omega);
        }
        // (top, inf): R_e = topRise, int_a^inf dw'/(w'^2 - w^2) = ln((a + w)/(a - w)) / (2w) for w < a.
        if (omega < top) {
            integral += (topRise - rise) * std::log((top + omega) / (top - omega)) / (2 * omega);
        }
        excessInductances[index] = 2 / std::numbers::pi * integral;
    }
    return excessInductances;
}

struct LadderFitData {
    double dcResistance;
    std::vector<double> frequencies;
};

// Residuals in log space: ln Re(Z) at every sweep frequency, then ln(Im(Z)/w) at every sweep frequency.
static void ladder_log_func(double *p, double *x, int m, int n, void *data) {
    auto* fitData = static_cast<LadderFitData*>(data);
    size_t numberStages = m / 2;
    std::vector<double> coefficients(m);
    ladder_coefficients_from_parameters(p, coefficients.data(), numberStages);
    size_t numberFrequencies = fitData->frequencies.size();
    for (size_t i = 0; i < numberFrequencies; ++i) {
        double frequency = fitData->frequencies[i];
        auto impedance = ladder_impedance(coefficients.data(), numberStages, frequency, fitData->dcResistance);
        x[i] = std::log(impedance.real());
        x[numberFrequencies + i] = std::log(impedance.imag() / (2 * std::numbers::pi * frequency));
    }
}

// Mean relative error the fitted winding ladder may keep against MKF's AC-resistance sweep before the export
// refuses it (ABT #2522). The ladder replaces that sweep inside the circuit simulator, so its error is the
// error of the simulated winding loss.
static constexpr double maximumLadderMeanRelativeError = 0.05;
// Mean relative error the ladder's excess inductance Im(Z)/w may keep against the causal target of MKF's resistance
// sweep (ladder_causal_excess_inductances) before the export refuses it (ABT #2522 round 9f).
static constexpr double maximumLadderMeanInductanceError = 0.05;

std::vector<std::vector<double>> calculate_ac_resistance_coefficients_per_winding_ladder(Magnetic magnetic, double temperature) {
    const size_t numberStages = 5;
    const size_t numberUnknowns = 2 * numberStages;  // [R1, L1, ..., R5, L5], as ladder_model reads them
    const size_t numberElements = 40;
    double startingFrequency = 0.1;
    double endingFrequency = 10000000;
    endingFrequency = CircuitSimulatorExporter::capped_sweep_stop(magnetic, startingFrequency, endingFrequency);  // ABT #2522: never past the material's data
    // ladder_model refuses any stage whose L/R settling time exceeds 100 us (abt #71), so a stage cannot have
    // its corner below 1/(2*pi*100 us) ~ 1.6 kHz. The initial guesses must respect that: the old start (every
    // coefficient 10, L1 1e-9) gave L/R = 1 s on stages 2-5, ladder_model answered its 1e30 penalty for every
    // trial point, levmar never moved, and the returned "fit" was the start itself, which the exporter's
    // range check then rejected silently (ABT #2522).
    const double maximumSettlingTime = ladderMaximumSettlingTime;
    auto coil = magnetic.get_coil();

    std::vector<std::vector<double>> acResistanceCoefficientsPerWinding;
    auto windingAcResistanceCurves = Sweeper::sweep_winding_resistances_over_frequency(magnetic, startingFrequency, endingFrequency, numberElements, temperature);
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        const Curve2D& windingAcResistanceData = windingAcResistanceCurves[windingIndex];
        auto frequenciesVector = windingAcResistanceData.get_x_points();
        auto valuePoints = windingAcResistanceData.get_y_points();
        if (frequenciesVector.size() != numberElements || valuePoints.size() != numberElements) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Winding " + std::to_string(windingIndex) + " AC-resistance sweep returned " + std::to_string(valuePoints.size()) +
                " points, the ladder fit needs " + std::to_string(numberElements));
        }
        for (auto value : valuePoints) {
            if (!(value > 0) || !std::isfinite(value)) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Winding " + std::to_string(windingIndex) + " AC-resistance sweep holds a non-positive resistance (" +
                    std::to_string(value) + " Ohm); no ladder can be fitted to it");
            }
        }
        double dcResistance = valuePoints[0];
        double maximumResistance = *std::max_element(valuePoints.begin(), valuePoints.end());

        auto targetInductances = ladder_causal_excess_inductances(frequenciesVector, valuePoints);
        for (size_t index = 0; index < numberElements; ++index) {
            if (!(targetInductances[index] > 0) || !std::isfinite(targetInductances[index])) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Winding " + std::to_string(windingIndex) + " AC-resistance ladder: the causal excess inductance of MKF's resistance sweep is " +
                    std::to_string(targetInductances[index]) + " H at " + std::to_string(frequenciesVector[index]) +
                    " Hz; an RL ladder's is positive at every frequency, so none can follow this sweep");
            }
        }
        LadderFitData fitData{dcResistance, std::vector<double>(frequenciesVector.begin(), frequenciesVector.end())};
        double logTargets[2 * numberElements];
        for (size_t index = 0; index < numberElements; ++index) {
            logTargets[index] = std::log(valuePoints[index]);
            logTargets[numberElements + index] = std::log(targetInductances[index]);
        }

        // Corner frequencies spread geometrically from where the resistance starts to rise (never below the
        // settling bound's 1.6 kHz) to the top of the sweep.
        double minimumCornerFrequency = 1.0 / (2 * std::numbers::pi * maximumSettlingTime);
        double risingFrequency = frequenciesVector.back();
        for (size_t index = 0; index < numberElements; ++index) {
            if (valuePoints[index] > 1.01 * dcResistance) {
                risingFrequency = frequenciesVector[index];
                break;
            }
        }
        double lowestCorner = std::max(risingFrequency, minimumCornerFrequency);
        double highestCorner = std::max(endingFrequency, lowestCorner * 10);

        double bestScore = DBL_MAX;
        double bestError = DBL_MAX;
        double bestInductanceError = DBL_MAX;
        std::vector<double> bestCoefficients;
        const double resistanceScales[] = {0.5, 1.0, 2.0};
        const double frequencyScales[] = {0.5, 1.0, 2.0};
        for (double resistanceScale : resistanceScales) {
            for (double frequencyScale : frequencyScales) {
                double coefficients[numberUnknowns];
                double resistanceRise = std::max(maximumResistance - dcResistance, 0.1 * dcResistance) * resistanceScale;
                for (size_t stage = 0; stage < numberStages; ++stage) {
                    double cornerFrequency = frequencyScale * lowestCorner *
                        std::pow(highestCorner / lowestCorner, (stage + 0.5) / static_cast<double>(numberStages));
                    double stageResistance = resistanceRise / static_cast<double>(numberStages);
                    // The stage's L shunts R_k plus the rest of the ladder: corner at (tail resistance)/L.
                    double tailResistance = resistanceRise * static_cast<double>(numberStages - stage) / static_cast<double>(numberStages);
                    double stageInductance = std::min(tailResistance / (2 * std::numbers::pi * cornerFrequency),
                                                      0.5 * maximumSettlingTime * stageResistance);
                    // The start in the fit's parameters (ladder_coefficients_from_parameters): the start's settling
                    // time sits on the bound at most, which the logistic reaches only in the limit, so it starts just inside.
                    double settlingTime = std::min(stageInductance / stageResistance, 0.99 * maximumSettlingTime);
                    coefficients[2 * stage] = std::log(stageResistance);
                    coefficients[2 * stage + 1] = std::log(settlingTime / (maximumSettlingTime - settlingTime));
                }
                double opts[5] = {1e-3, 1e-25, 1e-25, 1e-25, 1e-19};
                double info[10];
                // Its parameters are log R and logit tau, which start at 0 for every stage whose settling time starts at
                // half the bound: differentiated with a step relative to |p| they froze there (LevmarDifferenceStep).
                eigen_levmar_dif(ladder_log_func, coefficients, logTargets, numberUnknowns, 2 * numberElements, 10000, opts, info, NULL, NULL,
                                 static_cast<void*>(&fitData), LevmarDifferenceStep::RELATIVE_WITH_UNIT_FLOOR);
                double parameters[numberUnknowns];
                std::copy(coefficients, coefficients + numberUnknowns, parameters);
                ladder_coefficients_from_parameters(parameters, coefficients, numberStages);

                double errorAverage = 0;
                double inductanceErrorAverage = 0;
                for (size_t index = 0; index < numberElements; ++index) {
                    double modeled = CircuitSimulatorExporter::ladder_model(coefficients, frequenciesVector[index], dcResistance);
                    errorAverage += std::fabs(valuePoints[index] - modeled) / valuePoints[index];
                    double modeledInductance = ladder_impedance(coefficients, numberStages, frequenciesVector[index], dcResistance).imag() /
                                               (2 * std::numbers::pi * frequenciesVector[index]);
                    inductanceErrorAverage += std::fabs(modeledInductance / targetInductances[index] - 1);
                }
                errorAverage /= numberElements;
                inductanceErrorAverage /= numberElements;
                double score = errorAverage + inductanceErrorAverage;
                if (std::isfinite(score) && score < bestScore) {
                    bestScore = score;
                    bestError = errorAverage;
                    bestInductanceError = inductanceErrorAverage;
                    bestCoefficients.assign(coefficients, coefficients + numberUnknowns);
                }
            }
        }
        // ladder_model answers 1e30 for a negative coefficient or a stage slower than the settling bound, so a
        // finite error below the tolerance also certifies the coefficients are emittable.
        if (bestCoefficients.empty() || !(bestError <= maximumLadderMeanRelativeError)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Winding " + std::to_string(windingIndex) + " AC-resistance ladder: the best fit misses MKF's resistance sweep (" +
                std::to_string(startingFrequency) + " Hz to " + std::to_string(endingFrequency) + " Hz) by a mean " +
                (bestCoefficients.empty() ? std::string("of no finite value") : std::to_string(100 * bestError) + " %") +
                ", above the " + std::to_string(100 * maximumLadderMeanRelativeError) + " % the circuit export accepts");
        }
        if (!(bestInductanceError <= maximumLadderMeanInductanceError)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Winding " + std::to_string(windingIndex) + " AC-resistance ladder: the best fit's excess inductance Im(Z)/w misses the causal "
                "inductance of MKF's resistance sweep (" + std::to_string(startingFrequency) + " Hz to " + std::to_string(endingFrequency) +
                " Hz) by a mean " + std::to_string(100 * bestInductanceError) + " %, above the " +
                std::to_string(100 * maximumLadderMeanInductanceError) + " % the circuit export accepts");
        }
        acResistanceCoefficientsPerWinding.push_back(bestCoefficients);
    }
    return acResistanceCoefficientsPerWinding;
}

double CircuitSimulatorExporter::material_data_maximum_frequency(Magnetic magnetic) {
    // ABT #2522 (Alf's decision 2026-11-23, strict): the exporter's AC-resistance and core sweeps stop at the
    // highest frequency the material's data support, instead of evaluating its frequency models far outside
    // them (X-SMC29's quartic frequencyFactor gave mu_r = -548 at 3.9 MHz). The limit is the highest of the
    // ranges MAS declares: the tabulated complex permeability, the Steinmetz fits and
    // recommendations.maximumFrequency. A material that declares none of them has no stated range, and the
    // export cannot know how far its models hold: it throws.
    auto material = CoreLossesModel::resolve_loss_material(magnetic.get_core());
    std::optional<double> limit;
    auto raise = [&limit](double value) { limit = limit ? std::max(limit.value(), value) : value; };
    if (material.get_permeability().get_complex()) {
        raise(ComplexPermeability().get_frequency_range(material).second);
    }
    auto methods = Core::get_available_core_losses_methods(material);
    if (std::find(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::STEINMETZ) != methods.end()) {
        raise(CoreLossesModel::get_steinmetz_fitted_span(material).second);
    }
    if (material.get_recommendations() && material.get_recommendations()->get_maximum_frequency()) {
        raise(material.get_recommendations()->get_maximum_frequency().value());
    }
    if (!limit) {
        throw MaterialException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
            "Material " + material.get_name() + " has no declared frequency range (no tabulated complex permeability, "
            "no Steinmetz ranges, no recommendations.maximumFrequency): the circuit export cannot tell up to which "
            "frequency its models hold");
    }
    if (!(limit.value() > 0)) {
        throw MaterialException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
            "Material " + material.get_name() + ": its declared frequency data end at " + std::to_string(limit.value()) + " Hz");
    }
    return limit.value();
}

double CircuitSimulatorExporter::capped_sweep_stop(Magnetic magnetic, double start, double stop) {
    double limit = material_data_maximum_frequency(magnetic);
    if (limit >= stop) {
        return stop;
    }
    if (!(limit > start)) {
        throw MaterialException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
            "Material " + magnetic.get_core().resolve_material().get_name() + ": its data end at " + std::to_string(limit) +
            " Hz, below the " + std::to_string(start) + " Hz the circuit-export sweep starts at");
    }
    return limit;
}

std::pair<double, double> CircuitSimulatorExporter::core_resistance_fit_window(Magnetic magnetic) {
    // ABT #1456 (Alf's decision): a Steinmetz material's network is fitted over the span its Steinmetz
    // coefficients were fitted on (N87 25 kHz-1 MHz, P63 300 kHz-5 MHz), not over a fixed band: outside that
    // span the coefficients do not exist, and a fixed band would exclude every MHz grade. Every Steinmetz
    // material therefore exports; the exporters state the window in the netlist. A material evaluated with
    // another loss method (loss factor, vendor closed forms) declares no span and keeps 1 kHz-300 kHz.
    constexpr double defaultStartingFrequency = 1000;
    constexpr double defaultEndingFrequency = 300000;
    auto material = CoreLossesModel::resolve_loss_material(magnetic.get_core());
    auto methods = Core::get_available_core_losses_methods(material);
    if (std::find(methods.begin(), methods.end(), VolumetricCoreLossesMethodType::STEINMETZ) == methods.end()) {
        // ABT #2522: never past the material's data.
        return {defaultStartingFrequency, capped_sweep_stop(magnetic, defaultStartingFrequency, defaultEndingFrequency)};
    }
    auto [spanMinimum, spanMaximum] = CoreLossesModel::get_steinmetz_fitted_span(material);
    if (!(spanMaximum > spanMinimum)) {
        throw CalculationException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
            "Material " + material.get_name() + ": its Steinmetz span " + std::to_string(spanMinimum) + " Hz to " +
            std::to_string(spanMaximum) + " Hz is empty, no core-loss network can be fitted over it");
    }
    return {spanMinimum, spanMaximum};
}

static std::complex<double> core_network_impedance(const std::vector<double>& coefficients, CoreLossTopology topology, double frequency);

// Tolerances of Lmag in parallel with the emitted core network against MKF's magnetizing branch R_s(f) + j w L_t(f)
// (ABT #2522): the MEAN relative error on the core series resistance R_s over the fit window, and the WORST relative
// error on the frequency-dependent magnetizing inductance L_t (on the reactance, against |R_s + j w L_t|, where
// L_t <= 0 and the branch is no longer an inductance).
// The inductance tolerance is 5 % (Alf, 2026-11-23; it was 2 %). A passive network cannot carry a loss without
// moving the inductance: causality (Kramers-Kronig) ties the frequency dependence of L to the dissipation, a
// network dissipating R_s next to Lmag shifts the inductance by about 1/Q^2 at each frequency, and the finite
// number of stages that follows R_s over decades leaves a ripple of that order on L. Powders whose mu' rolls off
// over the window (MPP 200/300, High Flux 160) land at 2-4 % with the best network, which 2 % refused although
// the network reproduces their loss.
static constexpr double maximumCoreNetworkResistanceError = 0.10;
static constexpr double maximumCoreNetworkInductanceChange = 0.05;
// The complex-permeability fit window ends where the branch inductance L_t has risen this much over its start value
// (Alf, 2026-11-27): half the inductance tolerance. Lmag in parallel with an RL(C) network cannot raise the inductance,
// so the network's inductance error grows with the rise; stopping at the full 5 % left 3F36 (PQ 32/25, mu' up 4.9 % to
// 805 kHz) at a worst inductance error of 5.05 %; ending at 2.5 % (592 kHz) gives 2.7 %.
static constexpr double maximumCoreNetworkWindowInductanceRise = 0.5 * maximumCoreNetworkInductanceChange;
// The stage search stops when one more stage improves the best combined score by less than this (relative).
static constexpr double minimumStageImprovement = 0.01;
// Bound on the capacitor of the Rosano RLC stage Lc || (Rc + 1/(j w Cc)) (ABT #2522, Alf's decision of 2026-11-23).
// Derivation: the capacitor acts on the network only through its reactance 1/(w Cc) next to Rc in the same arm. Over
// the fit window w >= w_min (the window's lowest frequency) that reactance is at most 1/(w_min Cc); once it is below
// rosanoCapacitanceSignificance (1 %) of Rc at w_min it is below 1 % of Rc at EVERY window frequency, so the arm is Rc
// within 1 % and Cc no longer shapes the fitted impedance; it only acts below the window, where the fit has no data.
// So Cc <= Cmax = 1 / (rosanoCapacitanceSignificance * w_min * Rc), i.e. the arm's RC corner 1/(2 pi Rc Cc) stays
// at or above 1 % of the window's lowest frequency (two decades below it). Unbounded, the log-space fit drove Cc to
// 7e3-9e5 F on Edge and X-SMC designs (a "positive, finite" element that stalls ngspice at t ~ 1e-11 s). A fit whose
// best Cc sits at the bound is the stage Lc || Rc: the network is emitted as an RL network of the same stage count.
static constexpr double rosanoCapacitanceSignificance = 0.01;

namespace {
struct CoreShuntFitData {
    const double* frequencies;
    size_t numberFrequencies;
    double magnetizingInductance;    // the emitted Lmag the network sits in parallel with
    const double* seriesResistances; // R_s(f), MKF's core series resistance
    const double* targetInductances; // L_t(f) > 0, core_network_target_branch
    CoreLossTopology topology;
    size_t numberNetworkCoefficients; // ladder / Rosano coefficients
    CoreShuntNetwork* scratch;        // the network core_shunt_log_func rebuilds at every evaluation (one per fit thread)
};

// Cmax of the Rosano RLC stage for its arm resistance Rc over a window starting at w_min (rosanoCapacitanceSignificance).
double rosano_capacitance_bound(double armResistance, double minimumAngularFrequency) {
    return 1.0 / (rosanoCapacitanceSignificance * minimumAngularFrequency * armResistance);
}

// A Rosano coefficient vector with an RLC stage has an even size (4 + 2n); an RL network (the RLC stage at its bound,
// emitted as Lc || Rc) an odd one (1 + 2n).
bool rosano_has_rlc_stage(size_t numberNetworkCoefficients) {
    return numberNetworkCoefficients % 2 == 0;
}

// Weight of the reactance residual against the resistance one: the ratio of the two tolerances.
constexpr double coreShuntReactanceWeight = maximumCoreNetworkResistanceError / maximumCoreNetworkInductanceChange;

void core_shunt_network_from_log_parameters(const double* p, const CoreShuntFitData& fitData, CoreShuntNetwork& network) {
    network.topology = fitData.topology;
    network.coefficients.resize(fitData.numberNetworkCoefficients);
    for (size_t k = 0; k < fitData.numberNetworkCoefficients; ++k) {
        network.coefficients[k] = std::exp(p[k]);
    }
    if (fitData.topology == CoreLossTopology::ROSANO && rosano_has_rlc_stage(fitData.numberNetworkCoefficients)) {
        // The RLC stage's capacitor is held at or below its bound (rosanoCapacitanceSignificance): beyond it the fit
        // sees the bound, so the optimiser cannot run Cc off to values that do nothing in the window.
        size_t last = fitData.numberNetworkCoefficients - 1;
        double bound = rosano_capacitance_bound(network.coefficients[last - 2], 2 * std::numbers::pi * fitData.frequencies[0]);
        network.coefficients[last] = std::min(network.coefficients[last], bound);
    }
}

CoreShuntNetwork core_shunt_network_from_log_parameters(const double* p, const CoreShuntFitData& fitData) {
    CoreShuntNetwork network;
    core_shunt_network_from_log_parameters(p, fitData, network);
    return network;
}

// True when the log-parameters put the Rosano RLC stage's capacitor at (or past) its bound.
bool rosano_capacitance_at_bound(const double* p, const CoreShuntFitData& fitData) {
    if (fitData.topology != CoreLossTopology::ROSANO || !rosano_has_rlc_stage(fitData.numberNetworkCoefficients)) {
        return false;
    }
    size_t last = fitData.numberNetworkCoefficients - 1;
    return std::exp(p[last]) >= rosano_capacitance_bound(std::exp(p[last - 2]), 2 * std::numbers::pi * fitData.frequencies[0]);
}

// Residuals of the core network placed IN PARALLEL with the magnetizing inductance (ABT #2522), the quantities
// check_core_shunt_network measures: for each frequency log(Re(Z)/1 Ohm), matched to log(R_s), and the reactance,
// w_X*log(Im(Z)/(w*L_t(f))) matched to 0 (L_t > 0, search_core_shunt_network checks it). p holds the logarithms of
// the elements (all positive).
void core_shunt_log_func(double *p, double *x, int m, int n, void *data) {
    auto* fitData = static_cast<CoreShuntFitData*>(data);
    auto& network = *fitData->scratch;
    core_shunt_network_from_log_parameters(p, *fitData, network);
    for (size_t i = 0; i < fitData->numberFrequencies; ++i) {
        double w = 2 * std::numbers::pi * fitData->frequencies[i];
        auto total = parallel(std::complex<double>(0, w * fitData->magnetizingInductance),
                              CircuitSimulatorExporter::core_shunt_network_impedance(network, fitData->frequencies[i]));
        bool finite = std::isfinite(total.real()) && std::isfinite(total.imag());
        double targetInductance = fitData->targetInductances[i];
        x[i] = finite && total.real() > 0 ? std::log(total.real()) : 1e3;
        x[i + fitData->numberFrequencies] = finite && total.imag() > 0 ? coreShuntReactanceWeight * std::log(total.imag() / (w * targetInductance)) : 1e3;
    }
}

// The canonical twin of a fitted core network (ABT #2522, Alf's decision of 2026-11-29, option A).
// The series resistance (Rosano R1, Ridley R0) is often UNDETERMINED by the data: when a cell of the network acts as a
// flat resistor over the fit window, only the sum of the two resistances shapes the impedance there, every split of it
// fits equally (the Hmut fixture: profile error identical for R1 from 1 mOhm to 200 kOhm, two null singular values of
// the Jacobian; land/a18/probe), and the optimiser returns whichever split its start drifted to. A large R1 in series
// with the cells is harmless in the window but costs ngspice its time step at high drive (the Hmut deck: R1 204 kOhm
// failed "Timestep too small" at 1e4 A where the same network with R1 1 Ohm runs). So, after the fit, the series
// resistance moves into that cell, keeping coreNetworkSeriesResistanceResidualShare of the total (series + cell) so
// that an element is still written (a 0 left Lmag and the cell inductors in an inductor-only loop that ngspice
// reports singular; Alf's decision of 2026-11-29), and the cell's corner frequency is set to
// f_min * coreNetworkFlatCellCornerFraction.
// Rosano, RL cell R || L (Z = R / (1 - j R / (w L))):
//  - a FLAT RESISTOR when its corner R / (2 pi L) is at or below fraction * f_min: over the window x = R / (w L) <= 1 %,
//    so Re Z = R / (1 + x^2) is R within 1e-4 and Im Z = R x / (1 + x^2) at most 1 % of R, the same 1 % that makes a
//    capacitor insignificant (rosanoCapacitanceSignificance). With the total T = R1 + R, R1 becomes share * T and the
//    cell (1 - share) * T with its corner AT fraction * f_min: the same bound, now on the merged resistance. This also
//    covers a dead short R -> 0 (its corner -> 0).
//  - a SHORT when |Z| stays at or below fraction * R1 at every window frequency (an inductor far smaller than its
//    resistor, L -> 0): the cell carries at most 1 % of R1; with T = R1, R1 becomes share * T and the cell
//    (1 - share) * T with its corner at fraction * f_min.
//    A flat cell is preferred (its move is exact up to the corner); among cells of a kind, the first in order.
// Ridley, R0 + L1 || (R1 + Z2): stage 1 is a flat resistor when w L1 >= |R1 + Z2| / fraction at every window frequency
// (L1 carries at most 1 % of the current); with T = R0 + R1, R0 becomes share * T and R1 (1 - share) * T, and L1 is
// set so that min over the window of w L1 / |R1 + Z2| is exactly 1 / fraction. No other Ridley stage is in series
// with R0. (share = coreNetworkSeriesResistanceResidualShare.)
// Without such a cell the series resistance is determined by the data and stays. Non-finite results throw.
void canonicalize_core_network_series_resistance(CoreShuntNetwork& network, const std::vector<double>& frequencies) {
    auto& coefficients = network.coefficients;
    const double fraction = CircuitSimulatorExporter::coreNetworkFlatCellCornerFraction;
    const double share = CircuitSimulatorExporter::coreNetworkSeriesResistanceResidualShare;
    const double cornerFrequency = fraction * frequencies.front();
    auto refuse = [&](const std::string& what) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Core-loss network canonical twin: " + what + "; the network cannot be emitted");
    };
    if (network.topology == CoreLossTopology::ROSANO) {
        bool rlcStage = coefficients.size() % 2 == 0;
        size_t numberCells = rlcStage ? (coefficients.size() - 4) / 2 : (coefficients.size() - 1) / 2;
        double seriesResistance = coefficients[0];
        std::optional<size_t> flatCell, shortCell;
        for (size_t cell = 0; cell < numberCells && !flatCell; ++cell) {
            if (coefficients[1 + 2 * cell] / (2 * std::numbers::pi * coefficients[2 + 2 * cell]) <= cornerFrequency) {
                flatCell = cell;
            }
        }
        for (size_t cell = 0; cell < numberCells && !flatCell && !shortCell; ++cell) {
            bool isShort = true;
            for (double frequency : frequencies) {
                auto impedance = parallel(std::complex<double>(0, 2 * std::numbers::pi * frequency * coefficients[2 + 2 * cell]),
                                          std::complex<double>(coefficients[1 + 2 * cell], 0));
                if (!(std::abs(impedance) <= fraction * seriesResistance)) {
                    isShort = false;
                    break;
                }
            }
            if (isShort) {
                shortCell = cell;
            }
        }
        if (!flatCell && !shortCell) {
            return;
        }
        size_t cell = flatCell ? flatCell.value() : shortCell.value();
        double total = flatCell ? seriesResistance + coefficients[1 + 2 * cell] : seriesResistance;
        double residual = share * total;
        double resistance = total - residual;
        double inductance = resistance / (2 * std::numbers::pi * cornerFrequency);
        if (!(residual > 0) || !std::isfinite(residual) || !(resistance > 0) || !std::isfinite(resistance) || !(inductance > 0) || !std::isfinite(inductance)) {
            refuse("R1 " + std::to_string(residual) + " Ohm and cell " + std::to_string(cell + 1) + " R = " + std::to_string(resistance) + " Ohm, L = " + std::to_string(inductance) + " H");
        }
        coefficients[1 + 2 * cell] = resistance;
        coefficients[2 + 2 * cell] = inductance;
        coefficients[0] = residual;
        return;
    }
    // Ridley [R1, L1, ..., Rn, Ln, R0]; an even size has no R0.
    if (coefficients.size() % 2 == 0 || coefficients.size() < 3) {
        return;
    }
    size_t stageCount = coefficients.size() / 2;
    // |R1 + Z2| / w at each window frequency: the impedance behind stage 1's inductor over w.
    auto behindOverAngular = [&](double frequency) {
        double w = 2 * std::numbers::pi * frequency;
        std::complex<double> tail(0, 0);
        for (size_t k = stageCount; k-- > 1;) {
            tail = parallel(std::complex<double>(0, w * coefficients[2 * k + 1]), std::complex<double>(coefficients[2 * k], 0) + tail);
        }
        return std::abs(std::complex<double>(coefficients[0], 0) + tail) / w;
    };
    for (double frequency : frequencies) {
        if (!(behindOverAngular(frequency) <= fraction * coefficients[1])) {
            return;
        }
    }
    double total = coefficients[0] + coefficients.back();
    coefficients.back() = share * total;
    coefficients[0] = total - coefficients.back();
    double inductance = 0;
    for (double frequency : frequencies) {
        inductance = std::max(inductance, behindOverAngular(frequency) / fraction);
    }
    if (!(coefficients.back() > 0) || !std::isfinite(coefficients.back()) || !(coefficients[0] > 0) || !std::isfinite(coefficients[0]) ||
        !(inductance > 0) || !std::isfinite(inductance)) {
        refuse("R0 " + std::to_string(coefficients.back()) + " Ohm and stage 1 R = " + std::to_string(coefficients[0]) + " Ohm, L = " + std::to_string(inductance) + " H");
    }
    coefficients[1] = inductance;
}

// One fit of a network with `numberStages` frequency-dependent stages (Ridley: RL stages; Rosano: RL cells plus its
// RLC stage), from starts spread over the window. Ridley coefficients
// [R1, L1, ..., Rn, Ln, R0] (R0 fitted, not pinned); Rosano [R1, R2, L1, ..., Rc, Lc, Cc], or [R1, R2, L1, ..., Rc, Lc]
// when the best fit holds Cc at its bound (rosanoCapacitanceSignificance). Empty when no start converged to a finite
// network. The fit's start errors (in start order) and the chosen start come back with it (CoreShuntNetworkSearch).
struct CoreShuntFit {
    CoreShuntNetwork network;
    std::vector<double> startErrors;
    std::optional<size_t> chosenStart;
};

CoreShuntFit fit_core_shunt_network_with(const std::vector<double>& frequenciesVector, const std::vector<double>& seriesResistances,
                                         double magnetizingInductance, const std::vector<double>& targetInductances,
                                         CoreLossTopology topology, size_t numberStages) {
    const size_t numberElements = frequenciesVector.size();
    // The starts read the parallel resistance that dissipates the same power: R_p = R_s + (w L)^2 / R_s.
    std::vector<double> parallelResistances(numberElements);
    std::vector<double> targets(2 * numberElements, 0.0);
    for (size_t index = 0; index < numberElements; ++index) {
        double reactance = 2 * std::numbers::pi * frequenciesVector[index] * magnetizingInductance;
        parallelResistances[index] = seriesResistances[index] + reactance * reactance / seriesResistances[index];
        targets[index] = std::log(seriesResistances[index]);
    }
    double lowResistance = *std::min_element(parallelResistances.begin(), parallelResistances.end());
    double highResistance = *std::max_element(parallelResistances.begin(), parallelResistances.end());
    double fitStart = frequenciesVector.front();
    double fitStop = frequenciesVector.back();
    size_t numberNetworkCoefficients = topology == CoreLossTopology::ROSANO ? 2 * (numberStages - 1) + 4 : 2 * numberStages + 1;
    size_t numberParameters = numberNetworkCoefficients;
    CoreShuntFitData fitData{frequenciesVector.data(), numberElements, magnetizingInductance, seriesResistances.data(),
                             targetInductances.data(), topology, numberNetworkCoefficients, nullptr};

    const double dcScales[] = {0.3, 0.7};
    const double riseScales[] = {0.5, 1.0, 2.0};
    const double frequencyScales[] = {0.3, 1.0, 3.0};
    CoreShuntNetwork bestNetwork;
    bestNetwork.topology = topology;
    bool bestAtCapacitanceBound = false;
    CoreShuntFit fit;
    // Every start is an independent fit; they run on up to the caller's thread budget
    // (Settings::get_circuit_simulator_core_network_fit_threads) and are reduced below in their fixed order, so the
    // result is the same bits whatever the number of threads.
    struct StartResult {
        std::vector<double> logCoefficients;
        double error;
    };
    const size_t numberStarts = std::size(dcScales) * std::size(riseScales) * std::size(frequencyScales);
    std::vector<StartResult> startResults(numberStarts);
    auto run_start = [&](size_t start, CoreShuntNetwork& scratch) {
                double dcScale = dcScales[start / (std::size(riseScales) * std::size(frequencyScales))];
                double riseScale = riseScales[(start / std::size(frequencyScales)) % std::size(riseScales)];
                double frequencyScale = frequencyScales[start % std::size(frequencyScales)];
                CoreShuntFitData startFitData = fitData;
                startFitData.scratch = &scratch;
                std::vector<double> residuals(2 * numberElements);
                std::vector<double> coefficients(numberParameters);
                double seriesResistance = dcScale * lowResistance;
                double rise = std::max(highResistance - seriesResistance, 0.1 * highResistance) * riseScale;
                if (topology == CoreLossTopology::ROSANO) {
                    // n RL cells at transitions spread over the window, the RLC stage at the last one (n = 1: the
                    // classic Rosano start, one transition at the geometric centre of the window).
                    size_t numberCells = numberStages - 1;
                    double transition = 0;
                    coefficients[0] = seriesResistance;                                               // R1
                    for (size_t cell = 0; cell < numberCells; ++cell) {
                        transition = 2 * std::numbers::pi * frequencyScale * fitStart *
                            std::pow(fitStop / fitStart, static_cast<double>(cell + 1) / static_cast<double>(numberCells + 1));
                        coefficients[1 + 2 * cell] = 0.5 * rise / static_cast<double>(numberCells);  // R(k+1)
                        coefficients[2 + 2 * cell] = coefficients[1 + 2 * cell] / transition;         // Lk
                    }
                    coefficients[1 + 2 * numberCells] = 0.5 * rise;                                   // Rc
                    coefficients[2 + 2 * numberCells] = coefficients[1 + 2 * numberCells] / (2 * transition);  // Lc
                    coefficients[3 + 2 * numberCells] = 1.0 / (transition * transition * coefficients[2 + 2 * numberCells]);  // Cc
                }
                else {
                    for (size_t stage = 0; stage < numberStages; ++stage) {
                        double cornerFrequency = frequencyScale * fitStart *
                            std::pow(fitStop / fitStart, (stage + 0.5) / static_cast<double>(numberStages));
                        double tailResistance = rise * static_cast<double>(numberStages - stage) / static_cast<double>(numberStages);
                        coefficients[2 * stage] = rise / static_cast<double>(numberStages);
                        coefficients[2 * stage + 1] = tailResistance / (2 * std::numbers::pi * cornerFrequency);
                    }
                    coefficients[2 * numberStages] = seriesResistance;
                }
                std::vector<double> logCoefficients(numberParameters);
                for (size_t k = 0; k < numberParameters; ++k) {
                    logCoefficients[k] = std::log(coefficients[k]);
                }
                double opts[5] = {1e-3, 1e-25, 1e-25, 1e-25, 1e-19};
                double info[10];
                eigen_levmar_dif(core_shunt_log_func, logCoefficients.data(), targets.data(), static_cast<int>(numberParameters),
                                 static_cast<int>(2 * numberElements), 10000, opts, info, NULL, NULL, static_cast<void*>(&startFitData));
                core_shunt_log_func(logCoefficients.data(), residuals.data(), static_cast<int>(numberParameters), static_cast<int>(2 * numberElements), &startFitData);
                double error = 0;
                for (size_t index = 0; index < 2 * numberElements; ++index) {
                    error += (residuals[index] - targets[index]) * (residuals[index] - targets[index]);
                }
                startResults[start] = {std::move(logCoefficients), error};
    };
    const size_t numberThreads = std::min(numberStarts, Settings::GetInstance().get_circuit_simulator_core_network_fit_threads());
    if (numberThreads <= 1) {
        CoreShuntNetwork scratch;
        for (size_t start = 0; start < numberStarts; ++start) {
            run_start(start, scratch);
        }
    }
    else {
        // Workers start with default Settings (Settings::GetInstance is per thread): they get the caller's copy.
        const Settings parentSettings = Settings::GetInstance();
        std::atomic<size_t> nextStart{0};
        std::vector<std::exception_ptr> failures(numberThreads);
        auto work = [&](size_t worker) {
            try {
                CoreShuntNetwork scratch;
                for (size_t start = nextStart++; start < numberStarts; start = nextStart++) {
                    run_start(start, scratch);
                }
            }
            catch (...) {
                failures[worker] = std::current_exception();
            }
        };
        std::vector<std::thread> workers;
        for (size_t worker = 1; worker < numberThreads; ++worker) {
            workers.emplace_back([&, worker] {
                Settings::GetInstance() = parentSettings;
                work(worker);
            });
        }
        work(0);
        for (auto& worker : workers) {
            worker.join();
        }
        for (auto& failure : failures) {
            if (failure) {
                std::rethrow_exception(failure);
            }
        }
    }
    // The chosen start (ABT #2522, Alf's decision of 2026-11-29). Starts that reach the same minimum differ only in the
    // last bits of their error; choosing the strictly smallest (result.error < bestError) picked the winner on those
    // bits, so the network depended on the build (28 of the 125 exported designs; on twins of a degenerate fit, such
    // as R1 and a cell that is a flat resistor, the twins differ by 10 % in R1). Instead every start whose error ties
    // with the smallest is equal, and the FIRST of them in the fixed start order wins:
    //     E - E_min <= coreNetworkStartTieTolerance * E_min + 2 N coreNetworkStartTieResidual^2.
    // The relative tolerance (1e-4): over the 125 designs, the starts that converge to the same minimum have errors
    // within 2e-7 of each other (the optimiser's stopping point; most within 1e-12), and the nearest DISTINCT minimum
    // is 3 % above the best (start dump, land/a19/ties). 1e-4 sits between them, 2.7 decades above the first and 2.5
    // below the second, so neither a different rounding nor the optimiser's stopping point splits a tie, and no worse
    // minimum joins one. A relative error difference of 1e-4 is also far below the export's tolerances: the RMS
    // residual (a relative error: the residuals are logarithms) moves by 5e-5 of itself.
    // The absolute term (RMS log residual 1e-9 over the 2 N residuals): fits that reproduce the data to 1e-9 relative
    // (the eddy-current and POCO cores, errors near 1e-19) all reproduce it far below any tolerance (10 %, 5 %) yet
    // differ among themselves by tens of percent of their tiny error; they tie, and the first wins.
    // The errors are computed per start, independently of the thread budget, so the choice is the same at any
    // circuit_simulator_core_network_fit_threads.
    double minimumError = std::numeric_limits<double>::infinity();
    for (const auto& result : startResults) {
        fit.startErrors.push_back(std::isfinite(result.error) ? result.error : std::numeric_limits<double>::infinity());
        if (std::isfinite(result.error)) {
            minimumError = std::min(minimumError, result.error);
        }
    }
    if (std::isfinite(minimumError)) {
        double tieResidual = CircuitSimulatorExporter::coreNetworkStartTieResidual;
        double tie = CircuitSimulatorExporter::coreNetworkStartTieTolerance * minimumError + static_cast<double>(2 * numberElements) * tieResidual * tieResidual;
        for (size_t start = 0; start < numberStarts; ++start) {
            const auto& result = startResults[start];
            if (std::isfinite(result.error) && result.error - minimumError <= tie) {
                fit.chosenStart = start;
                bestNetwork = core_shunt_network_from_log_parameters(result.logCoefficients.data(), fitData);
                bestAtCapacitanceBound = rosano_capacitance_at_bound(result.logCoefficients.data(), fitData);
                break;
            }
        }
    }
    if (bestAtCapacitanceBound) {
        // The best Rosano fit holds its RLC stage's capacitor at the bound, where it no longer shapes the impedance in
        // the window (rosanoCapacitanceSignificance): the stage is Lc || Rc. Drop Cc, leaving the RL network of the same
        // stage count, [R1, R2, L1, ..., R(n+1), Ln, Rc, Lc] (the RL cells' [R, L] layout), and refine it with the same
        // fit from the bounded solution. The search checks it like any other network (core_shunt_network_errors).
        CoreShuntFitData rlFitData = fitData;
        rlFitData.numberNetworkCoefficients = numberNetworkCoefficients - 1;
        CoreShuntNetwork rlScratch;
        rlFitData.scratch = &rlScratch;
        std::vector<double> logCoefficients(rlFitData.numberNetworkCoefficients);
        for (size_t k = 0; k < rlFitData.numberNetworkCoefficients; ++k) {
            logCoefficients[k] = std::log(bestNetwork.coefficients[k]);
        }
        double opts[5] = {1e-3, 1e-25, 1e-25, 1e-25, 1e-19};
        double info[10];
        eigen_levmar_dif(core_shunt_log_func, logCoefficients.data(), targets.data(), static_cast<int>(rlFitData.numberNetworkCoefficients),
                         static_cast<int>(2 * numberElements), 10000, opts, info, NULL, NULL, static_cast<void*>(&rlFitData));
        bestNetwork = core_shunt_network_from_log_parameters(logCoefficients.data(), rlFitData);
        for (auto element : bestNetwork.coefficients) {
            if (!(element > 0) || !std::isfinite(element)) {
                fit.network = CoreShuntNetwork{topology, {}};
                return fit;
            }
        }
    }
    if (!bestNetwork.coefficients.empty()) {
        canonicalize_core_network_series_resistance(bestNetwork, frequenciesVector);
    }
    fit.network = bestNetwork;
    return fit;
}
}  // namespace

// Fit the core network so that, in parallel with Lmag, it reproduces MKF's complex impedance R_s(f) + j w L_t(f)
// (ABT #2522, Alf's decisions of 2026-11-23). The network grows until it meets the export's tolerances:
//  - stages: from the historical network (Ridley: three RL stages; Rosano: one RL cell and its RLC stage) up to
//    about one per decade of the window plus one. Where R_s rises over decades (X-SMC: R_s ~ f over 4.3 decades)
//    a stage per decade keeps the ripple of the network's resistance, and with it of its reactance, small.
//  - no capacitance: Lmag in parallel with an RL network is inductive at every frequency, and the exporter's target
//    is causal (core_network_target_branch: positive). A non-positive target throws.
// The search stops early when a stage no longer pays (Alf, 2026-11-23): once the best combined score of a stage count,
// max(mean R_s error / 10 %, worst inductance error / 5 %), improves on the best of the fewer stages by less than
// minimumStageImprovement (1 % relative), more stages will not reach the tolerances either, and a core that cannot be
// exported throws without fitting every stage count up to the cap.
// Returns the first network that meets the tolerances, otherwise the closest one found (the check then throws).

CoreShuntNetworkSearch CircuitSimulatorExporter::search_core_shunt_network(const std::vector<double>& frequenciesVector, const std::vector<double>& seriesResistances,
                                                                           double magnetizingInductance, const std::vector<double>& targetInductances, CoreLossTopology topology) {
    if (frequenciesVector.size() < 2 || seriesResistances.size() != frequenciesVector.size() || targetInductances.size() != frequenciesVector.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss network search: " + std::to_string(frequenciesVector.size()) + " frequencies, " +
                                    std::to_string(seriesResistances.size()) + " series resistances and " + std::to_string(targetInductances.size()) + " target inductances");
    }
    for (size_t index = 0; index < targetInductances.size(); ++index) {
        if (!(targetInductances[index] > 0) || !std::isfinite(targetInductances[index])) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss network search: the target inductance at " + std::to_string(frequenciesVector[index]) +
                                        " Hz is " + std::to_string(targetInductances[index]) + " H; Lmag in parallel with an RL network is inductive, the target must be positive");
        }
    }
    double decades = std::log10(frequenciesVector.back() / frequenciesVector.front());
    size_t firstStages = topology == CoreLossTopology::ROSANO ? 2 : 3;
    size_t lastStages = std::max(firstStages, static_cast<size_t>(std::ceil(decades)) + 1);

    CoreShuntNetworkSearch search;
    search.network.topology = topology;
    double bestScore = DBL_MAX;
    for (size_t numberStages = firstStages; numberStages <= lastStages; ++numberStages) {
        double bestScoreBefore = bestScore;
        double stageScore = DBL_MAX;
        auto fit = fit_core_shunt_network_with(frequenciesVector, seriesResistances, magnetizingInductance, targetInductances,
                                               topology, numberStages);
        search.startErrors.push_back(fit.startErrors);
        search.chosenStarts.push_back(fit.chosenStart);
        const auto& network = fit.network;
        if (!network.coefficients.empty()) {
            auto errors = core_shunt_network_errors(network, frequenciesVector, seriesResistances, magnetizingInductance, targetInductances);
            double score = std::max(errors.meanResistanceError / maximumCoreNetworkResistanceError, errors.worstReactanceError / maximumCoreNetworkInductanceChange);
            if (std::isfinite(score)) {
                stageScore = score;
            }
            if (errors.meanResistanceError <= maximumCoreNetworkResistanceError && errors.worstReactanceError <= maximumCoreNetworkInductanceChange) {
                search.stageCounts.push_back(numberStages);
                search.scores.push_back(stageScore);
                search.network = network;
                search.meetsTolerances = true;
                return search;
            }
            if (std::isfinite(score) && score < bestScore) {
                bestScore = score;
                search.network = network;
            }
        }
        search.stageCounts.push_back(numberStages);
        search.scores.push_back(stageScore);
        if (numberStages > firstStages && !(stageScore < (1 - minimumStageImprovement) * bestScoreBefore)) {
            break;
        }
    }
    return search;
}

bool CircuitSimulatorExporter::has_small_signal_core_data(Magnetic magnetic) {
    // ABT #2522 (Alf's decision of 2026-11-25): small-signal loss data are the material's TABULATED complex
    // permeability. The table ComplexPermeability derives from a frequency-dependent initial permeability (a closed
    // form fitted to mu' alone) is a model of mu'', not loss data, and does not count.
    auto material = magnetic.get_core().resolve_material();
    auto complex = material.get_permeability().get_complex();
    if (!complex) {
        return false;
    }
    auto isTable = [](const auto& part) {
        return std::holds_alternative<std::vector<PermeabilityPoint>>(part) && !std::get<std::vector<PermeabilityPoint>>(part).empty();
    };
    return isTable(complex->get_real()) && isTable(complex->get_imaginary());
}

namespace {
// ABT #2522: a loss with one flux exponent b is a linear network "at any flux" when |b - 2| is within this: over
// 10-300 mT its R_s then moves by at most (30)^0.05 = 1.19 (+-9 % about the reference flux).
constexpr double squareLawFluxExponentTolerance = 0.05;
// The flux density at which an exactly-B^2 term (Micrometals d f^2 B^2, POCO c (10 B f/1000)^2) is evaluated to
// read its series resistance. The resistance does not depend on it (P/B^2 is exact): it is the unit of the algebra,
// not an operating point.
constexpr double exactSquareLawEvaluationFluxDensity = 1.0;

// The lowest frequency at which the material's tabulated complex permeability holds a positive mu'' (ABT #2522).
double first_tabulated_loss_frequency(const CoreMaterial& material) {
    auto complex = material.get_permeability().get_complex();
    if (!complex || !std::holds_alternative<std::vector<PermeabilityPoint>>(complex->get_imaginary())) {
        throw MaterialDataMissingException(material.get_name(), "a tabulated imaginary permeability");
    }
    std::optional<double> lowest;
    for (const auto& point : std::get<std::vector<PermeabilityPoint>>(complex->get_imaginary())) {
        if (!point.get_frequency()) {
            throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Material " + material.get_name() + ": a tabulated imaginary permeability point has no frequency");
        }
        if (point.get_value() > 0 && (!lowest || point.get_frequency().value() < lowest.value())) {
            lowest = point.get_frequency().value();
        }
    }
    if (!lowest) {
        throw MaterialException(ErrorCode::MATERIAL_DATA_MISSING, "Material " + material.get_name() + ": its tabulated imaginary permeability holds no positive value");
    }
    return lowest.value();
}

std::optional<CoreLossesMethodData> default_method_data(const CoreMaterial& material, VolumetricCoreLossesMethodType method) {
    // The "default" variant, the one CoreLossesModel evaluates (method_data_of).
    for (const auto& [variantName, methods] : material.get_volumetric_losses()) {
        if (variantName != "default") {
            continue;
        }
        for (const auto& entry : methods) {
            if (std::holds_alternative<CoreLossesMethodData>(entry) && std::get<CoreLossesMethodData>(entry).get_method() == method) {
                return std::get<CoreLossesMethodData>(entry);
            }
        }
    }
    return std::nullopt;
}

bool has_volumetric_loss_points(const CoreMaterial& material) {
    for (const auto& [variantName, methods] : material.get_volumetric_losses()) {
        for (const auto& entry : methods) {
            if (!std::holds_alternative<CoreLossesMethodData>(entry)) {
                return true;
            }
        }
    }
    return false;
}

size_t loss_factor_frequency_count(const CoreLossesMethodData& data) {
    std::vector<double> frequencies;
    for (const auto& point : data.get_factors().value_or(std::vector<LossFactorPoint>{})) {
        if (!point.get_frequency()) {
            continue;
        }
        if (std::find(frequencies.begin(), frequencies.end(), point.get_frequency().value()) == frequencies.end()) {
            frequencies.push_back(point.get_frequency().value());
        }
    }
    return frequencies.size();
}

std::pair<double, double> loss_factor_frequency_span(const CoreLossesMethodData& data, const std::string& materialName) {
    double minimum = DBL_MAX;
    double maximum = 0;
    for (const auto& point : data.get_factors().value_or(std::vector<LossFactorPoint>{})) {
        if (point.get_frequency()) {
            minimum = std::min(minimum, point.get_frequency().value());
            maximum = std::max(maximum, point.get_frequency().value());
        }
    }
    if (!(maximum > minimum)) {
        throw MaterialDataMissingException(materialName, "loss factor at two or more frequencies");
    }
    return {minimum, maximum};
}

CoreLossNetworkSource square_law_source(VolumetricCoreLossesMethodType method, bool squareLaw) {
    switch (method) {
        case VolumetricCoreLossesMethodType::MAGNETICS: return squareLaw ? CoreLossNetworkSource::MAGNETICS_SQUARE_LAW : CoreLossNetworkSource::MAGNETICS_AT_REFERENCE_FLUX;
        case VolumetricCoreLossesMethodType::TDG: return squareLaw ? CoreLossNetworkSource::TDG_SQUARE_LAW : CoreLossNetworkSource::TDG_AT_REFERENCE_FLUX;
        case VolumetricCoreLossesMethodType::STEINMETZ: return squareLaw ? CoreLossNetworkSource::STEINMETZ_SQUARE_LAW : CoreLossNetworkSource::STEINMETZ_AT_REFERENCE_FLUX;
        default: throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss network: " + std::string(magic_enum::enum_name(method)) + " is not a power-law loss form");
    }
}

bool is_power_law_source(CoreLossNetworkSource source) {
    switch (source) {
        case CoreLossNetworkSource::MAGNETICS_SQUARE_LAW:
        case CoreLossNetworkSource::MAGNETICS_AT_REFERENCE_FLUX:
        case CoreLossNetworkSource::TDG_SQUARE_LAW:
        case CoreLossNetworkSource::TDG_AT_REFERENCE_FLUX:
        case CoreLossNetworkSource::STEINMETZ_SQUARE_LAW:
        case CoreLossNetworkSource::STEINMETZ_AT_REFERENCE_FLUX:
            return true;
        default:
            return false;
    }
}

bool is_eddy_source(CoreLossNetworkSource source) {
    return source == CoreLossNetworkSource::MICROMETALS_EDDY || source == CoreLossNetworkSource::POCO_EDDY;
}

// The export's reference flux density (CoreLossReferenceFlux) for a loss that is not proportional to B^2; there is no
// default (Alf, 2026-11-26): without one the export throws, naming the material and what needed it.
double required_reference_flux_density(const CoreMaterial& material, const std::optional<CoreLossReferenceFlux>& reference, const std::string& use) {
    if (!reference) {
        throw MissingCoreLossReferenceFluxException(material.get_name(), use);
    }
    return reference->magneticFluxDensityAcPeak;
}

// The single frequency of a loss factor measured at one frequency (CoreLossNetworkStatus::FITTED_ONE_FREQUENCY).
double loss_factor_single_frequency(const CoreLossesMethodData& data, const std::string& materialName) {
    for (const auto& point : data.get_factors().value_or(std::vector<LossFactorPoint>{})) {
        if (point.get_frequency()) {
            return point.get_frequency().value();
        }
    }
    throw MaterialDataMissingException(materialName, "loss factor frequency");
}

// MKF's volumetric loss (W/m^3) of the network source's term under a sinusoidal flux of peak B at f.
double source_volumetric_losses(const CoreMaterial& material, CoreLossNetworkSource source, double frequency, double magneticFluxDensity, double temperature) {
    switch (source) {
        case CoreLossNetworkSource::MICROMETALS_EDDY:
        case CoreLossNetworkSource::POCO_EDDY: {
            auto parts = CoreLossesProprietaryModel::get_volumetric_losses_parts(material, frequency, magneticFluxDensity, magneticFluxDensity);
            if (!parts.eddy) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Core-loss network of " + material.get_name() + ": its " +
                                           std::string(magic_enum::enum_name(parts.method)) + " formula has no eddy-current term");
            }
            return parts.eddy.value();
        }
        case CoreLossNetworkSource::MAGNETICS_SQUARE_LAW:
        case CoreLossNetworkSource::MAGNETICS_AT_REFERENCE_FLUX:
        case CoreLossNetworkSource::TDG_SQUARE_LAW:
        case CoreLossNetworkSource::TDG_AT_REFERENCE_FLUX:
            return CoreLossesProprietaryModel::get_volumetric_losses_parts(material, frequency, magneticFluxDensity, magneticFluxDensity).total;
        case CoreLossNetworkSource::STEINMETZ_SQUARE_LAW:
        case CoreLossNetworkSource::STEINMETZ_AT_REFERENCE_FLUX:
            return CoreLossesSteinmetzModel::get_volumetric_losses(CoreLossesModel::get_steinmetz_coefficients(material, frequency), frequency,
                                                                   magneticFluxDensity, magneticFluxDensity, temperature);
        default:
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss network: source " + std::string(magic_enum::enum_name(source)) + " is not loss-derived");
    }
}

// A copy of the material whose complex permeability is the loss factor's (ABT #2522): mu'(f) its initial
// permeability, mu''(f) = mu'(f) tan(delta)(f), tan(delta) = (tan(delta)/mu_i)(f) mu_i as CoreLossesLossFactorModel
// reads it, tabulated on a fine log grid over [start, stop] (the loss factor interpolated as that model does).
// evaluationFrequency, when given, is where every point's values are taken (a table bracketing one frequency).
CoreMaterial material_with_loss_factor_permeability(CoreMaterial material, double start, double stop, double temperature, size_t gridPoints = 64,
                                                    std::optional<double> evaluationFrequency = std::nullopt) {
    double lossFactorPermeability = InitialPermeability::get_initial_permeability(material, temperature);
    std::vector<PermeabilityPoint> realPoints;
    std::vector<PermeabilityPoint> imaginaryPoints;
    for (auto frequency : logarithmic_spaced_array(start, stop, gridPoints)) {
        double valuesFrequency = evaluationFrequency.value_or(frequency);
        double realPermeability = InitialPermeability::get_initial_permeability(material, temperature, std::nullopt, valuesFrequency);
        double lossTangent = CoreLossesLossFactorModel::get_loss_factor(material, valuesFrequency) * lossFactorPermeability;
        PermeabilityPoint real;
        real.set_frequency(frequency);
        real.set_value(realPermeability);
        PermeabilityPoint imaginary;
        imaginary.set_frequency(frequency);
        imaginary.set_value(realPermeability * lossTangent);
        realPoints.push_back(real);
        imaginaryPoints.push_back(imaginary);
    }
    ComplexPermeabilityData complex;
    complex.set_real(realPoints);
    complex.set_imaginary(imaginaryPoints);
    auto permeability = material.get_permeability();
    permeability.set_complex(complex);
    material.set_permeability(permeability);
    return material;
}

// The parallel resistance whose loss with Lmag at the branch's one frequency is the branch's series resistance.
double one_frequency_parallel_resistance(const SmallSignalCoreBranch& branch, const std::string& materialName) {
    double reactance = 2 * std::numbers::pi * branch.frequencies.front() * branch.magnetizingInductance;
    double seriesResistance = branch.seriesResistances.front();
    double discriminant = std::pow(reactance, 4) - 4 * seriesResistance * seriesResistance * reactance * reactance;
    if (!(discriminant >= 0)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Core-loss network of " + materialName + ": its loss factor's R_s " + std::to_string(seriesResistance) + " Ohm exceeds half the reactance " +
            std::to_string(reactance) + " Ohm, beyond what a resistor in parallel with Lmag dissipates");
    }
    return (reactance * reactance + std::sqrt(discriminant)) / (2 * seriesResistance);
}
}  // namespace

CoreLossNetworkPlan CircuitSimulatorExporter::core_loss_network_plan(Magnetic magnetic, std::optional<CoreLossReferenceFlux> reference) {
    // ABT #2522 (Alf's design of 2026-11-25): the network's source is the material's loss data form, small-signal data
    // first, then the vendor formulas that separate an exact eddy term, then the power laws.
    auto material = CoreLossesModel::resolve_loss_material(magnetic.get_core());
    CoreLossNetworkPlan plan;
    plan.status = CoreLossNetworkStatus::FITTED;
    plan.reference = reference;
    if (has_small_signal_core_data(magnetic)) {
        plan.source = CoreLossNetworkSource::COMPLEX_PERMEABILITY;
        return plan;
    }
    auto lossFactor = default_method_data(material, VolumetricCoreLossesMethodType::LOSS_FACTOR);
    if (lossFactor && loss_factor_frequency_count(lossFactor.value()) >= 2) {
        plan.source = CoreLossNetworkSource::LOSS_FACTOR;
        return plan;
    }
    if (default_method_data(material, VolumetricCoreLossesMethodType::MICROMETALS)) {
        plan.source = CoreLossNetworkSource::MICROMETALS_EDDY;
        return plan;
    }
    if (default_method_data(material, VolumetricCoreLossesMethodType::POCO)) {
        plan.source = CoreLossNetworkSource::POCO_EDDY;
        return plan;
    }
    for (auto method : {VolumetricCoreLossesMethodType::MAGNETICS, VolumetricCoreLossesMethodType::TDG, VolumetricCoreLossesMethodType::STEINMETZ}) {
        auto data = default_method_data(material, method);
        if (!data) {
            continue;
        }
        std::vector<double> exponents;
        if (method == VolumetricCoreLossesMethodType::MAGNETICS) {
            exponents.push_back(data->get_b().value());
        }
        else if (method == VolumetricCoreLossesMethodType::TDG) {
            exponents.push_back(data->get_a().value());   // 1000 (10 B)^a (b f/1000 + c (f/1000)^d)
        }
        else {
            auto [windowStart, windowStop] = core_resistance_fit_window(magnetic);
            const auto ranges = data->get_ranges().value();
            for (const auto& range : ranges) {
                double rangeMinimum = range.get_minimum_frequency().value_or(0);
                double rangeMaximum = range.get_maximum_frequency().value_or(DBL_MAX);
                if (rangeMaximum >= windowStart && rangeMinimum <= windowStop) {
                    exponents.push_back(range.get_beta());
                }
            }
            if (exponents.empty()) {
                throw MaterialException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN, "Material " + material.get_name() +
                                        ": no Steinmetz range overlaps the core-loss window");
            }
        }
        plan.minimumFluxExponent = *std::min_element(exponents.begin(), exponents.end());
        plan.maximumFluxExponent = *std::max_element(exponents.begin(), exponents.end());
        bool squareLaw = std::fabs(plan.minimumFluxExponent - 2) <= squareLawFluxExponentTolerance &&
                         std::fabs(plan.maximumFluxExponent - 2) <= squareLawFluxExponentTolerance;
        plan.source = square_law_source(method, squareLaw);
        if (squareLaw) {
            // Alf, 2026-11-26: a square law needs no flux. With a reference the law is evaluated at it (the design's
            // flux); without one at 1 T, where k f^a B^b is its coefficient: b taken as exactly 2, the netlist states b
            // and the drift factors at 10 mT and 300 mT.
            plan.referenceFluxDensity = reference ? reference->magneticFluxDensityAcPeak : exactSquareLawEvaluationFluxDensity;
        }
        else {
            plan.referenceFluxDensity = required_reference_flux_density(material, reference, "power-law core-loss network (flux exponent " +
                                                                        std::to_string(plan.minimumFluxExponent) + " to " + std::to_string(plan.maximumFluxExponent) + ")");
        }
        return plan;
    }
    plan.source = CoreLossNetworkSource::NONE;
    if (lossFactor) {
        // Alf, 2026-11-26: one parallel resistor matching the loss factor's loss at its one frequency, valid near it only.
        plan.source = CoreLossNetworkSource::LOSS_FACTOR;
        plan.status = CoreLossNetworkStatus::FITTED_ONE_FREQUENCY;
    }
    else if (default_method_data(material, VolumetricCoreLossesMethodType::ROSHEN) || has_volumetric_loss_points(material)) {
        plan.status = CoreLossNetworkStatus::UNSUPPORTED_LOSS_FORM;
    }
    else {
        plan.status = CoreLossNetworkStatus::NO_LOSS_DATA;
    }
    return plan;
}

SmallSignalCoreBranch CircuitSimulatorExporter::core_loss_branch(Magnetic magnetic, double temperature, const CoreLossNetworkPlan& plan, size_t numberPoints) {
    auto material = CoreLossesModel::resolve_loss_material(magnetic.get_core());
    if (plan.status != CoreLossNetworkStatus::FITTED && plan.status != CoreLossNetworkStatus::FITTED_ONE_FREQUENCY) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss branch of " + material.get_name() + ": its network plan is " +
                                    std::string(magic_enum::enum_name(plan.status)) + ", there is nothing to fit");
    }
    if (plan.source == CoreLossNetworkSource::NONE) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss branch of " + material.get_name() + ": its network plan is " +
                                    std::string(magic_enum::enum_name(plan.status)) + " with no source (CoreLossNetworkSource::NONE)");
    }
    if (numberPoints < 2) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss branch: " + std::to_string(numberPoints) + " points; at least 2 are needed");
    }
    SmallSignalCoreBranch branch;
    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    branch.magnetizingInductance = resolve_dimensional_values(MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(core, coil).get_magnetizing_inductance());
    if (!(branch.magnetizingInductance > 0) || !std::isfinite(branch.magnetizingInductance)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Core-loss branch: the magnetizing inductance is " + std::to_string(branch.magnetizingInductance) + " H");
    }
    if (plan.status == CoreLossNetworkStatus::FITTED_ONE_FREQUENCY) {
        // ABT #2522 (Alf, 2026-11-26): a loss factor at one frequency f0 is the branch at f0 only: mu' the initial
        // permeability there, mu'' = mu' tan(delta), through MKF's magnetizing branch, scaled to Lmag at f0.
        auto lossFactor = default_method_data(material, VolumetricCoreLossesMethodType::LOSS_FACTOR);
        double singleFrequency = loss_factor_single_frequency(lossFactor.value(), material.get_name());
        // A two-point table bracketing f0 with the values at f0 (the table interpolation needs two frequencies; only f0 is read).
        auto branchMaterial = material_with_loss_factor_permeability(material, singleFrequency * (1 - 1e-3), singleFrequency * (1 + 1e-3), temperature, 2, singleFrequency);
        Impedance impedance;
        impedance.set_tabulated_complex_permeability_only(true);
        auto model = impedance.build_magnetizing_branch_model(magnetic, temperature);
        model.coreMaterial = branchMaterial;
        auto z = impedance.impedance_from_model(model, singleFrequency);
        double inductance = z.imag() / (2 * std::numbers::pi * singleFrequency);
        if (!(z.real() > 0) || !(inductance > 0) || !std::isfinite(z.real()) || !std::isfinite(inductance)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss branch of " + material.get_name() + " at its loss factor's frequency " + std::to_string(singleFrequency) + " Hz: R_s " +
                std::to_string(z.real()) + " Ohm, L " + std::to_string(inductance) + " H; both must be positive");
        }
        branch.anchorScale = branch.magnetizingInductance / inductance;
        branch.windowStart = singleFrequency;
        branch.windowStop = singleFrequency;
        branch.frequencies = {singleFrequency};
        branch.seriesResistances = {z.real() * branch.anchorScale};
        branch.inductances = {branch.magnetizingInductance};
        return branch;
    }
    auto [windowMinimum, windowMaximum] = core_resistance_fit_window(magnetic);

    if (plan.source == CoreLossNetworkSource::COMPLEX_PERMEABILITY || plan.source == CoreLossNetworkSource::LOSS_FACTOR) {
        // ABT #2522 (Alf's decision of 2026-11-25): the network follows the material's small-signal loss data, its
        // complex permeability mu(f) = mu'(f) - j mu''(f), through MKF's magnetizing branch
        // Z_m(f) = j w N^2 / (R_core(mu=1)/mu(f) + R_gap) (Impedance::build_magnetizing_branch_model, the gap lossless).
        // Z_m is the series form the network is fitted against: Re Z_m = R_s (w L0 mu'' ungapped), Im Z_m / w = L_t.
        double tableMinimum;
        double tableMaximum;
        CoreMaterial branchMaterial = material;
        if (plan.source == CoreLossNetworkSource::COMPLEX_PERMEABILITY) {
            std::tie(tableMinimum, tableMaximum) = ComplexPermeability().get_frequency_range(material);
        }
        else {
            auto lossFactor = default_method_data(material, VolumetricCoreLossesMethodType::LOSS_FACTOR);
            std::tie(tableMinimum, tableMaximum) = loss_factor_frequency_span(lossFactor.value(), material.get_name());
        }
        double start = std::max(tableMinimum, windowMinimum);
        double stop = std::min(tableMaximum, windowMaximum);
        if (!(stop > start)) {
            throw MaterialException(ErrorCode::MATERIAL_FREQUENCY_OUT_OF_SPAN,
                "Material " + material.get_name() + ": its " + std::string(magic_enum::enum_name(plan.source)) + " data span " + std::to_string(tableMinimum) +
                " Hz to " + std::to_string(tableMaximum) + " Hz, outside the core-loss window " + std::to_string(windowMinimum) + " Hz to " +
                std::to_string(windowMaximum) + " Hz; no core network can be fitted");
        }
        if (plan.source == CoreLossNetworkSource::LOSS_FACTOR) {
            branchMaterial = material_with_loss_factor_permeability(material, start, stop, temperature);
        }
        Impedance impedance;
        impedance.set_tabulated_complex_permeability_only(true);
        auto model = impedance.build_magnetizing_branch_model(magnetic, temperature);
        model.coreMaterial = branchMaterial;
        auto branchAt = [&](double frequency) { return impedance.impedance_from_model(model, frequency); };

        // The realisable stretch, scanned on a fine grid: from the first frequency with a loss (a tabulated mu'' of 0
        // is a loss below the measurement's resolution, which no finite resistance of the network represents) to the
        // last one before the inductance rises past half the inductance tolerance over its start value, or loses its loss or its sign.
        const size_t scanPoints = 200;
        std::optional<double> realisableStart;
        double realisableStop = 0;
        double startInductance = 0;
        // The stretch starts no lower than the first TABULATED frequency with a positive mu'' (ABT #2522, agent 10):
        // a tabulated 0 is a loss below the measurement's resolution, and the table's interpolation between that 0 and
        // the first measured loss is not a measurement either. Mix 40 tabulates mu'' = 0 at 10, 20 and 40 kHz and 2.24
        // at 100 kHz: interpolated, R_s rose 10^4-fold between 40.6 and 300 kHz (as f^4.6), which no network in
        // parallel with Lmag follows (an RL network's conductance cannot rise with frequency), and the export threw.
        double firstMeasuredLoss = start;
        if (plan.source == CoreLossNetworkSource::COMPLEX_PERMEABILITY) {
            firstMeasuredLoss = first_tabulated_loss_frequency(material);
        }
        for (auto frequency : logarithmic_spaced_array(std::max(start, firstMeasuredLoss), stop, scanPoints)) {
            auto z = branchAt(frequency);
            double inductance = z.imag() / (2 * std::numbers::pi * frequency);
            if (!realisableStart) {
                if (z.real() > 0 && inductance > 0) {
                    realisableStart = frequency;
                    startInductance = inductance;
                    realisableStop = frequency;
                }
                continue;
            }
            if (!(z.real() > 0) || !(inductance > 0) || inductance > (1 + maximumCoreNetworkWindowInductanceRise) * startInductance) {
                break;
            }
            realisableStop = frequency;
        }
        if (!realisableStart || !(realisableStop > realisableStart.value())) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Material " + material.get_name() + ": between " + std::to_string(start) + " Hz and " + std::to_string(stop) +
                " Hz its small-signal permeability gives no stretch with a positive loss and an inductance that does not rise "
                "more than " + std::to_string(100 * maximumCoreNetworkWindowInductanceRise) + " %; no core network in parallel with Lmag follows it");
        }
        branch.windowStart = realisableStart.value();
        branch.windowStop = realisableStop;
        branch.frequencies = logarithmic_spaced_array(branch.windowStart, branch.windowStop, numberPoints);
        branch.anchorScale = branch.magnetizingInductance / startInductance;
        for (auto frequency : branch.frequencies) {
            auto z = branchAt(frequency) * branch.anchorScale;
            double inductance = z.imag() / (2 * std::numbers::pi * frequency);
            if (!(z.real() > 0) || !std::isfinite(z.real()) || !(inductance > 0) || !std::isfinite(inductance)) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Core-loss branch of " + material.get_name() + " at " + std::to_string(frequency) + " Hz: R_s " + std::to_string(z.real()) +
                    " Ohm, L " + std::to_string(inductance) + " H; both must be positive");
            }
            branch.seriesResistances.push_back(z.real());
            branch.inductances.push_back(inductance);
        }
        return branch;
    }

    // Loss-derived sources (ABT #2522): the series resistance that dissipates MKF's volumetric loss with the
    // magnetizing current. Sinusoidal flux of peak B: I_peak = B N A_e / Lmag (flux linkage Lmag I = N B A_e, gap or
    // not), I_rms^2 = I_peak^2 / 2, so R_s = P_v V_e / I_rms^2 = 2 P_v V_e Lmag^2 / (B N A_e)^2. For a term exactly in
    // B^2 the flux cancels; for a power law it is the reference flux density, stated in the netlist.
    if (!core.get_processed_description()) {
        throw CoreNotProcessedException("Core-loss branch of " + magnetic.get_reference() + ": the core is not processed");
    }
    auto effectiveParameters = core.get_processed_description()->get_effective_parameters();
    double effectiveArea = effectiveParameters.get_effective_area();
    double effectiveVolume = effectiveParameters.get_effective_volume();
    if (coil.get_functional_description().empty()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss branch of " + magnetic.get_reference() + ": the coil has no windings");
    }
    double numberTurns = static_cast<double>(coil.get_functional_description()[0].get_number_turns());
    if (!(effectiveArea > 0) || !(effectiveVolume > 0) || !(numberTurns > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss branch of " + magnetic.get_reference() + ": A_e " + std::to_string(effectiveArea) +
                                    " m2, V_e " + std::to_string(effectiveVolume) + " m3, N " + std::to_string(numberTurns) + "; all must be positive");
    }
    double fluxDensity = is_eddy_source(plan.source) ? exactSquareLawEvaluationFluxDensity : plan.referenceFluxDensity.value();
    branch.windowStart = windowMinimum;
    branch.windowStop = windowMaximum;
    branch.anchorScale = 1;
    branch.frequencies = logarithmic_spaced_array(windowMinimum, windowMaximum, numberPoints);
    double conversion = 2 * effectiveVolume * branch.magnetizingInductance * branch.magnetizingInductance /
                        std::pow(fluxDensity * numberTurns * effectiveArea, 2);
    for (auto frequency : branch.frequencies) {
        double volumetricLosses = source_volumetric_losses(material, plan.source, frequency, fluxDensity, temperature);
        double seriesResistance = volumetricLosses * conversion;
        if (!(seriesResistance > 0) || !std::isfinite(seriesResistance)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss branch of " + material.get_name() + " at " + std::to_string(frequency) + " Hz: " +
                std::string(magic_enum::enum_name(plan.source)) + " gives " + std::to_string(volumetricLosses) + " W/m3, R_s " +
                std::to_string(seriesResistance) + " Ohm; it must be positive");
        }
        branch.seriesResistances.push_back(seriesResistance);
    }
    // The branch in its series form, from the loss through the complex reluctance (core_network_target_branch, Alf's
    // decision of 2026-11-27): R_s,in above is the conductance of that loss at the flux times (w Lmag)^2; the branch's own
    // series resistance and inductance follow from it.
    auto target = core_network_target_branch(magnetic, branch.frequencies, branch.seriesResistances, branch.magnetizingInductance, temperature);
    branch.seriesResistances = target.seriesResistances;
    branch.inductances = target.inductances;
    return branch;
}

SmallSignalCoreBranch CircuitSimulatorExporter::small_signal_core_branch(Magnetic magnetic, double temperature, size_t numberPoints) {
    if (!has_small_signal_core_data(magnetic)) {
        throw MaterialDataMissingException(magnetic.get_core().resolve_material().get_name(), "tabulated complex permeability, the small-signal core loss the circuit export's core network is fitted to");
    }
    CoreLossNetworkPlan plan;
    plan.source = CoreLossNetworkSource::COMPLEX_PERMEABILITY;
    plan.status = CoreLossNetworkStatus::FITTED;
    return core_loss_branch(magnetic, temperature, plan, numberPoints);
}

CoreShuntNetwork CircuitSimulatorExporter::calculate_core_shunt_network(Magnetic magnetic, double temperature, CoreLossTopology topology,
                                                                        std::optional<CoreLossReferenceFlux> reference) {
    // ABT #2522 (Alf's design of 2026-11-25): the network in parallel with Lmag is fitted so that the two together
    // reproduce MKF's magnetizing branch for the material's loss data form (core_loss_network_plan, core_loss_branch).
    // It replaces the fit to the Steinmetz loss of a virtual 1 A rms, whose flux (0.9-1.4 T on residual-gap ferrites)
    // was outside every Steinmetz fit. A material without a source has no network: its status, no coefficients.
    CoreShuntNetwork network;
    network.topology = topology;
    network.plan = core_loss_network_plan(magnetic, reference);
    if (network.plan.status == CoreLossNetworkStatus::FITTED_ONE_FREQUENCY) {
        // One resistor in parallel with Lmag that dissipates the branch's loss at f0 exactly: Re(j w Lmag || R_p) = R_s,
        // R_s R_p^2 - X^2 R_p + R_s X^2 = 0 with X = w Lmag, the low-loss root.
        auto branch = core_loss_branch(magnetic, temperature, network.plan);
        network.coefficients = {one_frequency_parallel_resistance(branch, magnetic.get_core().resolve_material().get_name())};
        network.windowStart = branch.windowStart;
        network.windowStop = branch.windowStop;
        return network;
    }
    if (network.plan.status != CoreLossNetworkStatus::FITTED) {
        return network;
    }
    auto branch = core_loss_branch(magnetic, temperature, network.plan);
    auto plan = network.plan;
    network = search_core_shunt_network(branch.frequencies, branch.seriesResistances, branch.magnetizingInductance, branch.inductances, topology).network;
    network.plan = plan;
    network.windowStart = branch.windowStart;
    network.windowStop = branch.windowStop;
    return network;
}

std::vector<double> CircuitSimulatorExporter::calculate_core_resistance_coefficients(Magnetic magnetic, double temperature, CoreLossTopology topology) {
    const size_t numberUnknowns = 6;

    const size_t numberElements = 20;
    const size_t numberElementsPlusOne = 21;
    size_t loopIterations = 15;
    auto [startingFrequency, endingFrequency] = core_resistance_fit_window(magnetic);
    auto coil = magnetic.get_coil();

    std::vector<double> coreResistanceCoefficients;


    Curve2D coreResistanceData = Sweeper().sweep_core_resistance_over_frequency(magnetic, startingFrequency, endingFrequency, numberElements, temperature);
    auto frequenciesVector = coreResistanceData.get_x_points();

    auto valuePoints = coreResistanceData.get_y_points();
    double coreResistances[numberElements];
    size_t numPoints = std::min(valuePoints.size(), numberElements);
    for (size_t index = 0; index < numPoints; ++index) {
        coreResistances[index] = valuePoints[index];
    }

    double bestError = DBL_MAX;
    double initialState = 10;
    std::vector<double> bestCoreResistanceCoefficients;

    if (topology == CoreLossTopology::ROSANO) {
        // Rosano model: Z = R1 + (L1||R2) + (L2||(R3+1/sC1))
        // coefficients: [R1, R2, L1, R3, L2, C1]
        // Fit in log space for uniform relative error across wide dynamic range
        double frequencies[numberElements];
        double logCoreResistances[numberElements];
        size_t numFreqs = std::min(frequenciesVector.size(), numberElements);
        for (size_t index = 0; index < numFreqs; ++index) {
            frequencies[index] = frequenciesVector[index];
            logCoreResistances[index] = std::log(coreResistances[index]);
        }

        double Rmin = coreResistances[0];
        double Rmax = coreResistances[numPoints - 1];
        double fMid = std::sqrt(frequenciesVector.front() * frequenciesVector.back());
        double wMid = 2 * std::numbers::pi * fMid;

        // For series model Z = R1 + (L1||R2) + (L2||(R3+1/sC1)):
        // At DC: Z = R1, so R1 ≈ Rmin
        // At high freq: Z ≈ R1 + R2 + R3, so R2+R3 ≈ Rmax
        double rScales[] = {0.5, 1.0, 2.0};
        double freqScales[] = {0.3, 1.0, 3.0};
        double splitRatios[] = {0.5};

        for (double rScale : rScales) {
            if (bestError < 0.05) break;  // Early exit if already good (<5%)
            for (double freqScale : freqScales) {
                if (bestError < 0.05) break;
                for (double splitRatio : splitRatios) {
                double coefficients[numberUnknowns];
                double wTransition = wMid * freqScale;
                double Rrange = (Rmax - Rmin) * rScale;
                if (Rrange <= 0) Rrange = Rmax * rScale;

                // R1: DC floor
                coefficients[0] = Rmin * rScale;
                if (coefficients[0] <= 0) coefficients[0] = 1e-9;
                // R2: RL stage high-freq contribution
                coefficients[1] = Rrange * splitRatio;
                if (coefficients[1] <= 0) coefficients[1] = 1e-6;
                // L1: transition frequency for RL stage
                coefficients[2] = coefficients[1] / wTransition;
                if (coefficients[2] <= 0) coefficients[2] = 1e-9;
                // R3: RLC stage contribution
                coefficients[3] = Rrange * (1.0 - splitRatio);
                if (coefficients[3] <= 0) coefficients[3] = 1e-6;
                // L2: transition frequency for RLC stage
                coefficients[4] = coefficients[3] / (wTransition * 2);
                if (coefficients[4] <= 0) coefficients[4] = 1e-9;
                // C1: resonance around transition frequency
                coefficients[5] = 1.0 / (wTransition * wTransition * coefficients[4]);
                if (coefficients[5] <= 0) coefficients[5] = 1e-9;

                double opts[5], info[10];
                opts[0] = 1e-03;
                opts[1] = 1e-25;
                opts[2] = 1e-25;
                opts[3] = 1e-25;
                opts[4] = 1e-19;

                eigen_levmar_dif(CircuitSimulatorExporter::core_rosano_func, coefficients, logCoreResistances, numberUnknowns, numberElements, 10000, opts, info, NULL, NULL, static_cast<void*>(&frequencies));

                // Check for negative values (invalid physically)
                bool allPositive = true;
                for (size_t i = 0; i < numberUnknowns; ++i) {
                    if (coefficients[i] <= 0) { allPositive = false; break; }
                }
                if (!allPositive) continue;

                double errorAverage = 0;
                for (size_t index = 0; index < frequenciesVector.size(); ++index) {
                    double modeledResistance = CircuitSimulatorExporter::core_rosano_model(coefficients, frequenciesVector[index]);
                    double error = fabs(valuePoints[index] - modeledResistance) / valuePoints[index];
                    errorAverage += error;
                }
                errorAverage /= frequenciesVector.size();

                if (errorAverage < bestError) {
                    bestError = errorAverage;
                    bestCoreResistanceCoefficients.clear();
                    for (auto coefficient : coefficients) {
                        bestCoreResistanceCoefficients.push_back(coefficient);
                    }
                }
            }
            }
        }

        // Post-fit validation: ensure impedance is well-behaved
        if (!bestCoreResistanceCoefficients.empty()) {
            // Check 1: monotonicity — Z should not drop by more than 50%
            double prevZ = 0;
            bool monotonic = true;
            for (size_t i = 0; i < frequenciesVector.size(); ++i) {
                double z = core_rosano_model(bestCoreResistanceCoefficients.data(), frequenciesVector[i]);
                if (z <= 0 || (i > 0 && z < prevZ * 0.5)) {
                    monotonic = false;
                    break;
                }
                prevZ = z;
            }
            if (!monotonic) {
                // Neutralize C1 to remove resonance
                double fMin = frequenciesVector.front();
                double wMin = 2 * std::numbers::pi * fMin;
                double R3 = bestCoreResistanceCoefficients[3];
                bestCoreResistanceCoefficients[5] = 1.0 / (wMin * R3 * 1000.0);
            }

            // Check 2: impedance at mid-frequency must match the Steinmetz data within 10x
            size_t midIdx = frequenciesVector.size() / 2;
            double zModel = core_rosano_model(bestCoreResistanceCoefficients.data(), frequenciesVector[midIdx]);
            double zData = valuePoints[midIdx];
            if (zModel < zData * 0.1 || zModel > zData * 10.0) {
                // Bad fit — discard and return empty (callers handle empty = no core loss network)
                bestCoreResistanceCoefficients.clear();
            }
        }
    } else {
        // Ridley model: R0 + L1 || (R1 + L2 || (R2 + L3 || R3))
        for (size_t loopIndex = 0; loopIndex < loopIterations; ++loopIndex) {
            double coefficients[numberUnknowns];
            for (size_t index = 0; index < numberUnknowns; ++index) {
                coefficients[index] = initialState;
            }
            double opts[5], info[10];

            opts[0] = 1e-03;
            opts[1] = 1e-25;
            opts[2] = 1e-25;
            opts[3] = 1e-25;
            opts[4] = 1e-19;

            double dcResistanceAndfrequencies[numberElementsPlusOne];
            dcResistanceAndfrequencies[0] = coreResistances[0];
            for (size_t index = 0; index < frequenciesVector.size(); ++index) {
                dcResistanceAndfrequencies[index + 1] = frequenciesVector[index];
            }

            eigen_levmar_dif(CircuitSimulatorExporter::core_ladder_func, coefficients, coreResistances, numberUnknowns, numberElements, 10000, opts, info, NULL, NULL, static_cast<void*>(&dcResistanceAndfrequencies));

            double errorAverage = 0;
            for (size_t index = 0; index < frequenciesVector.size(); ++index) {
                double modeledAcResistance = CircuitSimulatorExporter::core_ladder_model(coefficients, frequenciesVector[index], coreResistances[0]);
                double error = fabs(valuePoints[index] - modeledAcResistance) / valuePoints[index];
                errorAverage += error;
            }

            errorAverage /= frequenciesVector.size();
            initialState /= 10;

            if (errorAverage < bestError) {
                bestError = errorAverage;
                bestCoreResistanceCoefficients.clear();
                for (auto coefficient : coefficients) {
                    bestCoreResistanceCoefficients.push_back(coefficient);
                }
            }
        }
        // The Ridley fit pins the series DC resistance to the measured
        // coreResistances[0], which the emitters need to reproduce the fitted
        // impedance. Append it as a trailing odd element: layout becomes
        // [R1, L1, R2, L2, R3, L3, R0] (odd size => last element is R0).
        if (!bestCoreResistanceCoefficients.empty()) {
            bestCoreResistanceCoefficients.push_back(coreResistances[0]);
        }
    }
    return bestCoreResistanceCoefficients;
}


// Complex impedance of the core-loss network exactly as emit_core_ladder_spice / emit_core_rosano_spice wire it.
static std::complex<double> core_network_impedance(const std::vector<double>& coefficients, CoreLossTopology topology, double frequency) {
    double w = 2 * std::numbers::pi * frequency;
    if (topology == CoreLossTopology::ROSANO) {
        // R1 + sum_k (Lk || R(k+1)) + (Lc || (Rc + 1/(jwCc))), coefficients [R1, R2, L1, ..., R(n+1), Ln, Rc, Lc, Cc]
        // (n = 1: [R1, R2, L1, R3, L2, C1]). An odd size [R1, R2, L1, ..., R(n+1), Ln] is the RL network (the RLC
        // stage at its capacitance bound, emitted as an RL cell).
        bool rlcStage = coefficients.size() % 2 == 0;
        size_t numberCells = rlcStage ? (coefficients.size() - 4) / 2 : (coefficients.size() - 1) / 2;
        std::complex<double> total(coefficients[0], 0);
        for (size_t cell = 0; cell < numberCells; ++cell) {
            total += parallel(std::complex<double>(0, w * coefficients[2 + 2 * cell]), std::complex<double>(coefficients[1 + 2 * cell], 0));
        }
        if (!rlcStage) {
            return total;
        }
        total += parallel(std::complex<double>(0, w * coefficients[2 + 2 * numberCells]),
                          std::complex<double>(coefficients[1 + 2 * numberCells], -1.0 / (w * coefficients[3 + 2 * numberCells])));
        return total;
    }
    // R0 + L1 || (R1 + L2 || (R2 + ... Ln || Rn)), coefficients [R1, L1, ..., Rn, Ln, R0]
    size_t stageCount = coefficients.size() / 2;
    double dcResistance = (coefficients.size() % 2 == 1) ? coefficients.back() : 0.0;
    std::complex<double> tail(0, 0);
    for (size_t k = stageCount; k-- > 0;) {
        tail = parallel(std::complex<double>(0, w * coefficients[2 * k + 1]), std::complex<double>(coefficients[2 * k], 0) + tail);
    }
    return std::complex<double>(dcResistance, 0) + tail;
}

CoreLossTargetBranch CircuitSimulatorExporter::core_network_target_branch(Magnetic magnetic, const std::vector<double>& frequencies, const std::vector<double>& seriesResistances,
                                                                          double magnetizingInductance, [[maybe_unused]] double temperature) {
    // ABT #2522: the magnetizing branch the core network must reproduce for a loss-derived source, derived from the
    // core LOSS consistently with causality (Alf's decision 2026-11-23), not read from the material's permeability data.
    //
    // RELUCTANCE FORM (Alf's decision of 2026-11-27). The branch is j w N^2 / R(w), R = R' + j R'' the complex
    // reluctance of the flux path: the core's complex reluctance plus the gap's, which is real (lossless). At a flux of
    // peak B the branch dissipates P = w (B A_e)^2 R'' / 2, so MKF's loss at that flux sets the imaginary reluctance
    // directly, R'' = 2 P_v V_e / (w (B A_e)^2), and the gap never enters it. The admittance is R / (j w N^2): an
    // inductance N^2 / R' in parallel with a conductance R'' / (w N^2) = 2 P_v V_e / (w N B A_e)^2. A loss exactly in
    // f^2 at fixed flux (POCO, MICROMETALS_EDDY) is therefore one constant resistor in parallel with Lmag. The series form
    // used before (the causal relation applied to the core's series complex inductance) cannot represent that: it
    // asked a low-Q core for an inductance Lmag in series with R_s, which Lmag in parallel with any RL network cannot
    // reach (Somaloy 110i 5P at 200 kHz, Q 3.87: >= 6.25 % inductance error), and it needed the gap's share of the
    // reluctance, refusing ("shunts it too much") losses that a gapped core dissipates without difficulty.
    //
    // INPUT: seriesResistances are MKF's core series resistance with the magnetizing current through Lmag,
    // R_s,in = 2 P_v V_e Lmag^2 / (B N A_e)^2 (core_loss_branch; the core-resistance sweep at its current gives the same
    // form). R_s,in / (w Lmag)^2 is the branch conductance above, so y = R'' / N^2 = R_s,in / (w Lmag^2).
    // CAUSALITY: Kramers-Kronig in its local power-law form for the reluctance: where R'' ~ w^q,
    //     dR' / d ln w = q cot(q pi / 2) R''                                   (exact for R - R_inf = C (j w)^q)
    // (2/pi) R'' at q = 0 (constant-Q, hysteresis-like: R' rises, L falls), 0 at q = 1 (eddy: R' constant), negative for
    // 1 < q < 2; |q| >= 2 throws. The gap adds a constant to R' and nothing to R'', so the relation holds for the whole
    // path. Between the given points ln R_s,in is linear in ln f, so q is constant on each interval and the relation
    // integrates exactly: x_k = x_(k-1) + q cot(q pi/2) y_(k-1) expm1(q d) / q, x = R' / N^2, d = ln(w_k / w_(k-1)).
    // ANCHOR: the parallel inductance N^2 / R' is Lmag at frequencies.front() (the emitted DC-bias level, which the
    // network is placed in parallel with); the series inductance there is then Lmag / (1 + 1/Q^2), Q = x / y.
    // OUTPUT: the branch in the series form the network is fitted against, Z = j w / (x + j y):
    //     R_s = w y / (x^2 + y^2),  L_t = x / (x^2 + y^2).
    // MKF's loss and its complex permeability (tabulated, or derived from a frequencyFactor) are separate data and
    // need not obey this: the measured loss is the reference; the inductance follows from it. The exported L(f) can
    // therefore differ from MKF's permeability model by up to tens of percent at the top of the window for low-Q powders;
    // MKF's L(f) elsewhere (impedance sweeps, advisers) is unchanged.
    if (frequencies.empty() || frequencies.size() != seriesResistances.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss network target: " + std::to_string(frequencies.size()) + " frequencies and " +
                                    std::to_string(seriesResistances.size()) + " core series resistances");
    }
    if (!(magnetizingInductance > 0) || !std::isfinite(magnetizingInductance)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Core-loss network target: the magnetizing inductance is " + std::to_string(magnetizingInductance) + " H");
    }
    for (size_t index = 0; index < frequencies.size(); ++index) {
        if (!(frequencies[index] > 0) || !std::isfinite(frequencies[index]) || (index > 0 && !(frequencies[index] > frequencies[index - 1]))) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss network target: the frequencies must be positive and increasing (" +
                                        std::to_string(frequencies[index]) + " Hz at index " + std::to_string(index) + ")");
        }
        if (!(seriesResistances[index] > 0) || !std::isfinite(seriesResistances[index])) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss network target: the core series resistance at " + std::to_string(frequencies[index]) + " Hz is " +
                std::to_string(seriesResistances[index]) + " Ohm");
        }
    }
    auto materialName = magnetic.get_core().resolve_material().get_name();

    // q cot(q pi / 2), the power-law Kramers-Kronig factor; its q -> 0 limit is 2/pi (series x cot x = 1 - x^2/3 - ...).
    auto powerLawFactor = [&](double q, double frequency) {
        if (!std::isfinite(q) || !(std::fabs(q) < 2)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss network target: at " + std::to_string(frequency) + " Hz the imaginary reluctance of the " + materialName +
                " core varies as w^" + std::to_string(q) + ", outside the |q| < 2 where its power-law "
                "Kramers-Kronig relation dR'/d ln w = q cot(q pi/2) R'' holds");
        }
        double x = 0.5 * std::numbers::pi * q;
        if (std::fabs(x) < 1e-4) {
            return (2 / std::numbers::pi) * (1 - x * x / 3);
        }
        return q / std::tan(x);
    };
    // expm1(q d) / q, its q -> 0 limit d.
    auto growth = [](double q, double logStep) {
        if (std::fabs(q * logStep) < 1e-12) {
            return logStep;
        }
        return std::expm1(q * logStep) / q;
    };
    auto angular = [](double frequency) { return 2 * std::numbers::pi * frequency; };

    std::vector<double> imaginary;  // y = R'' / N^2
    for (size_t index = 0; index < frequencies.size(); ++index) {
        imaginary.push_back(seriesResistances[index] / (angular(frequencies[index]) * magnetizingInductance * magnetizingInductance));
    }
    CoreLossTargetBranch target;
    double real = 1.0 / magnetizingInductance;  // x = R' / N^2, anchored at the window start
    for (size_t index = 0; index < frequencies.size(); ++index) {
        if (index > 0) {
            double logStep = std::log(frequencies[index] / frequencies[index - 1]);
            double q = std::log(imaginary[index] / imaginary[index - 1]) / logStep;
            real += powerLawFactor(q, frequencies[index]) * imaginary[index - 1] * growth(q, logStep);
            if (!(real > 0) || !std::isfinite(real)) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Core-loss network target: the causal real reluctance of the " + materialName + " core reaches " + std::to_string(real) +
                    " N^2/H at " + std::to_string(frequencies[index]) + " Hz: the core loss over the window is too large for an inductance that starts at " +
                    std::to_string(magnetizingInductance) + " H");
            }
        }
        double y = imaginary[index];
        double magnitude = real * real + y * y;
        target.seriesResistances.push_back(angular(frequencies[index]) * y / magnitude);
        target.inductances.push_back(real / magnitude);
    }
    return target;
}

std::complex<double> CircuitSimulatorExporter::core_shunt_network_impedance(const CoreShuntNetwork& network, double frequency) {
    return core_network_impedance(network.coefficients, network.topology, frequency);
}

CoreShuntNetworkErrors CircuitSimulatorExporter::core_shunt_network_errors(const CoreShuntNetwork& network, const std::vector<double>& frequencies,
                                                                           const std::vector<double>& seriesResistances, double magnetizingInductance,
                                                                           const std::vector<double>& targetInductances) {
    // The reactance is judged as an inductance, relative to L_t (ABT #2522); the fit (core_shunt_log_func)
    // minimises the same quantities.
    CoreShuntNetworkErrors errors;
    for (size_t index = 0; index < frequencies.size(); ++index) {
        if (!(targetInductances[index] > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Core-loss network errors: the target inductance at " + std::to_string(frequencies[index]) +
                                        " Hz is " + std::to_string(targetInductances[index]) + " H; it must be positive");
        }
        double w = 2 * std::numbers::pi * frequencies[index];
        auto total = parallel(std::complex<double>(0, w * magnetizingInductance), core_shunt_network_impedance(network, frequencies[index]));
        errors.meanResistanceError += std::fabs(total.real() - seriesResistances[index]) / seriesResistances[index];
        double reactanceError = std::fabs(total.imag() / w - targetInductances[index]) / targetInductances[index];
        if (!std::isfinite(reactanceError)) {
            reactanceError = std::numeric_limits<double>::infinity();
        }
        if (reactanceError > errors.worstReactanceError || index == 0) {
            errors.worstReactanceError = reactanceError;
            errors.worstFrequency = frequencies[index];
        }
    }
    errors.meanResistanceError /= frequencies.size();
    return errors;
}

void CircuitSimulatorExporter::check_core_shunt_network(Magnetic magnetic, double temperature, const CoreShuntNetwork& network) {
    // The network is checked against the material's own plan (for the reference it carries), never against the plan it
    // claims: a network whose source or status is not the material's is refused.
    {
        auto plan = core_loss_network_plan(magnetic, network.plan.reference);
        if (plan.source != network.plan.source || plan.status != network.plan.status) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss network of " + magnetic.get_core().resolve_material().get_name() + " claims " + std::string(magic_enum::enum_name(network.plan.source)) +
                ", " + std::string(magic_enum::enum_name(network.plan.status)) + "; the material's plan is " + std::string(magic_enum::enum_name(plan.source)) +
                ", " + std::string(magic_enum::enum_name(plan.status)));
        }
    }
    if (network.plan.status == CoreLossNetworkStatus::FITTED_ONE_FREQUENCY) {
        auto branch = core_loss_branch(magnetic, temperature, network.plan);
        double expected = one_frequency_parallel_resistance(branch, magnetic.get_core().resolve_material().get_name());
        if (network.coefficients.size() != 1 || !(std::fabs(network.coefficients[0] / expected - 1) <= 1e-9)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss network (FITTED_ONE_FREQUENCY) of " + magnetic.get_core().resolve_material().get_name() + " holds " +
                std::to_string(network.coefficients.size()) + " coefficients; it must be the one parallel resistance " + std::to_string(expected) + " Ohm");
        }
        return;
    }
    if (network.plan.status != CoreLossNetworkStatus::FITTED) {
        auto plan = core_loss_network_plan(magnetic, network.plan.reference);
        if (!network.coefficients.empty() || plan.status != network.plan.status) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss network marked " + std::string(magic_enum::enum_name(network.plan.status)) + " holds " + std::to_string(network.coefficients.size()) +
                " coefficients for material " + magnetic.get_core().resolve_material().get_name() + ", whose plan is " + std::string(magic_enum::enum_name(plan.status)));
        }
        return;
    }
    const auto& coefficients = network.coefficients;
    bool wellFormed = network.topology == CoreLossTopology::ROSANO ? (coefficients.size() >= 6 || (coefficients.size() >= 3 && coefficients.size() % 2 == 1))
                                                                   : (coefficients.size() >= 3 && coefficients.size() % 2 == 1);
    if (!wellFormed) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Core-loss network has " + std::to_string(coefficients.size()) + " coefficients, which do not form a " +
            std::string(network.topology == CoreLossTopology::ROSANO ? "Rosano network (R1, n RL cells, RLC stage: 4 + 2n; RL network: 1 + 2n)" : "Ridley ladder (n RL stages and R0: 2n + 1)"));
    }
    for (auto element : coefficients) {
        if (!(element > 0) || !std::isfinite(element)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss network holds a non-positive or non-finite element (" + std::to_string(element) + "); it cannot be emitted");
        }
    }
    auto branch = core_loss_branch(magnetic, temperature, network.plan);
    double fitStart = branch.windowStart;
    double fitStop = branch.windowStop;
    double inductance = branch.magnetizingInductance;
    const auto& frequencies = branch.frequencies;
    const auto& seriesResistances = branch.seriesResistances;
    const auto& targetInductances = branch.inductances;
    auto errors = core_shunt_network_errors(network, frequencies, seriesResistances, inductance, targetInductances);
    if (!(errors.meanResistanceError <= maximumCoreNetworkResistanceError)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Core-loss network check: Lmag in parallel with the fitted network misses MKF's core series resistance over " +
            std::to_string(fitStart) + " Hz to " + std::to_string(fitStop) + " Hz by a mean " + std::to_string(100 * errors.meanResistanceError) +
            " %, above the " + std::to_string(100 * maximumCoreNetworkResistanceError) + " % the circuit export accepts");
    }
    if (!(errors.worstReactanceError <= maximumCoreNetworkInductanceChange)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Core-loss network check: Lmag in parallel with the fitted network misses MKF's frequency-dependent magnetizing inductance by " + std::to_string(100 * errors.worstReactanceError) +
            " % at " + std::to_string(errors.worstFrequency) + " Hz, above the " + std::to_string(100 * maximumCoreNetworkInductanceChange) +
            " % the circuit export accepts");
    }
}

std::vector<std::vector<double>> calculate_ac_resistance_coefficients_per_winding_analytical(Magnetic magnetic, double temperature) {
    const size_t numberUnknowns = 3;  // analytical_model only uses x[0], x[1], x[2]
    const size_t numberElements = 20;

    double startingFrequency = 0.1;
    double endingFrequency = 1000000;
    endingFrequency = CircuitSimulatorExporter::capped_sweep_stop(magnetic, startingFrequency, endingFrequency);  // ABT #2522: never past the material's data
    auto coil = magnetic.get_coil();

    std::vector<std::vector<double>> acResistanceCoefficientsPerWinding;
    auto windingAcResistanceCurves = Sweeper::sweep_winding_resistances_over_frequency(magnetic, startingFrequency, endingFrequency, numberElements, temperature);
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        const Curve2D& windingAcResistanceData = windingAcResistanceCurves[windingIndex];
        auto frequenciesVector = windingAcResistanceData.get_x_points();

        auto points = windingAcResistanceData.get_y_points();
        double acResistances[numberElements];
        size_t numPoints = std::min(points.size(), numberElements);
        for (size_t index = 0; index < numPoints; ++index) {
            acResistances[index] = points[index];
        }

        double coefficients[numberUnknowns];
        for (size_t index = 0; index < numberUnknowns; ++index) {
            coefficients[index] = 1;
        }
        double opts[5], info[10];

        double lmInitMu = 1e-03;
        double lmStopThresh = 1e-25;
        double lmDiffDelta = 1e-19;

        opts[0]= lmInitMu;
        opts[1]= lmStopThresh;
        opts[2]= lmStopThresh;
        opts[3]= lmStopThresh;
        opts[4]= lmDiffDelta;

        double frequencies[numberElements];
        size_t numFreqs = std::min(frequenciesVector.size(), numberElements);
        for (size_t index = 0; index < numFreqs; ++index) {
            frequencies[index] = frequenciesVector[index];
        }

        eigen_levmar_dif(CircuitSimulatorExporter::analytical_func, coefficients, acResistances, numberUnknowns, numberElements, 10000, opts, info, NULL, NULL, static_cast<void*>(&frequencies));

        acResistanceCoefficientsPerWinding.push_back(std::vector<double>());
        for (auto coefficient : coefficients) {
            acResistanceCoefficientsPerWinding.back().push_back(coefficient);
        }

    }
    return acResistanceCoefficientsPerWinding;
}

std::vector<std::vector<double>> CircuitSimulatorExporter::calculate_ac_resistance_coefficients_per_winding(Magnetic magnetic, double temperature, CircuitSimulatorExporterCurveFittingModes mode) {
    if (mode == CircuitSimulatorExporterCurveFittingModes::LADDER) {
        return calculate_ac_resistance_coefficients_per_winding_ladder(magnetic, temperature);
    }
    else if (mode == CircuitSimulatorExporterCurveFittingModes::ROSANO) {
        return calculate_ac_resistance_coefficients_per_winding_rosano(magnetic, temperature, false);
    }
    else if (mode == CircuitSimulatorExporterCurveFittingModes::ROSANO_RLC) {
        // Rosano + one terminal RLC stage. The fitter only commits the
        // RLC topology when it improves the average error by ≥ 20 % vs
        // the pure-RL fit, so this mode is a strict superset: worst case
        // it returns identical coefficients to ROSANO.
        return calculate_ac_resistance_coefficients_per_winding_rosano(magnetic, temperature, true);
    }
    else if (mode == CircuitSimulatorExporterCurveFittingModes::ANALYTICAL) {
        return calculate_ac_resistance_coefficients_per_winding_analytical(magnetic, temperature);
    }
    // FRACPOLE (2) was removed (ABT #2522, Alf 2026-11-27); AUTO is resolved by the caller (resolve_curve_fitting_mode).
    throw_unsupported_curve_fitting_mode(static_cast<int>(mode), "calculate_ac_resistance_coefficients_per_winding");
}

// =============================================================================
// MUTUAL RESISTANCE LADDER FITTING
// Based on Hesterman (2020) "Mutual Resistance" paper.
//
// The mutual resistance R_ij represents cross-coupling losses between windings.
// It can be positive (reduces losses when currents oppose) or negative
// (increases losses). The sign typically changes with frequency.
//
// We fit an R-L ladder network to model the frequency dependence:
//   R_mutual(f) = R0 + parallel(L1, R1 + parallel(L2, R2 + ...))
//
// This is similar to the self-resistance ladder but R0 can be negative.
// =============================================================================

// Ladder model for mutual resistance - allows negative values
static double mutual_resistance_ladder_model(double x[], double frequency, double dcResistance) {
    double w = 2 * std::numbers::pi * frequency;
    auto R0 = std::complex<double>(dcResistance);
    auto R1 = std::complex<double>(x[0], 0);
    auto L1 = std::complex<double>(0, w * x[1]);
    auto R2 = std::complex<double>(x[2], 0);
    auto L2 = std::complex<double>(0, w * x[3]);
    auto R3 = std::complex<double>(x[4], 0);
    auto L3 = std::complex<double>(0, w * x[5]);

    // For mutual resistance, parameters can be negative (except inductances)
    // Only check inductances are positive
    if (x[1] < 0 || x[3] < 0 || x[5] < 0) {
        return 1e30;  // Large penalty
    }

    return (R0 + parallel(L1, R1 + parallel(L2, R2 + parallel(L3, R3)))).real();
}

// Data structure for mutual resistance fitting
struct MutualResistanceFitData {
    double dcMutualResistance;
    std::vector<double> frequencies;
};

static void mutual_resistance_ladder_func(double *p, double *x, int m, int n, void *data) {
    MutualResistanceFitData* fitData = static_cast<MutualResistanceFitData*>(data);
    double dcResistance = fitData->dcMutualResistance;
    
    for(int i = 0; i < n; ++i) {
        x[i] = mutual_resistance_ladder_model(p, fitData->frequencies[i], dcResistance);
    }
}

std::vector<CircuitSimulatorExporter::MutualResistanceCoefficients> 
CircuitSimulatorExporter::calculate_mutual_resistance_coefficients(Magnetic magnetic, double temperature) {
    const size_t numberUnknowns = 6;  // 3 R-L pairs for mutual resistance
    const size_t numberElements = 20;
    const size_t loopIterations = 10;
    double startingFrequency = 100;
    double endingFrequency = 1000000;
    endingFrequency = CircuitSimulatorExporter::capped_sweep_stop(magnetic, startingFrequency, endingFrequency);  // ABT #2522: never past the material's data
    
    auto coil = magnetic.get_coil();
    size_t numWindings = coil.get_functional_description().size();
    
    std::vector<MutualResistanceCoefficients> allMutualCoeffs;
    
    // Only calculate for multi-winding components
    if (numWindings < 2) {
        return allMutualCoeffs;
    }
    
    // Get resistance matrix at multiple frequencies
    auto resistanceMatrices = Sweeper::sweep_resistance_matrix_over_frequency(
        magnetic, startingFrequency, endingFrequency, numberElements, temperature, "log");
    
    if (resistanceMatrices.empty()) {
        return allMutualCoeffs;
    }
    
    // Extract frequencies
    std::vector<double> frequencies;
    for (const auto& matrix : resistanceMatrices) {
        frequencies.push_back(matrix.get_frequency());
    }
    
    // Get winding names
    auto& functionalDescription = coil.get_functional_description();
    std::vector<std::string> windingNames;
    for (const auto& winding : functionalDescription) {
        windingNames.push_back(winding.get_name());
    }
    
    // Calculate coefficients for each winding pair
    for (size_t i = 0; i < numWindings; ++i) {
        for (size_t j = i + 1; j < numWindings; ++j) {
            MutualResistanceCoefficients mutualCoeffs;
            mutualCoeffs.windingIndex1 = i;
            mutualCoeffs.windingIndex2 = j;
            
            // Extract mutual resistance values at each frequency
            std::vector<double> mutualResistances(numberElements);
            for (size_t k = 0; k < numberElements; ++k) {
                auto& magnitude = resistanceMatrices[k].get_magnitude();
                auto it_i = magnitude.find(windingNames[i]);
                if (it_i != magnitude.end()) {
                    auto it_j = it_i->second.find(windingNames[j]);
                    if (it_j != it_i->second.end()) {
                        mutualResistances[k] = it_j->second.get_nominal().value();
                    }
                }
            }
            
            // DC mutual resistance (from lowest frequency)
            mutualCoeffs.dcMutualResistance = mutualResistances[0];
            
            // Prepare data for fitting
            MutualResistanceFitData fitData;
            fitData.dcMutualResistance = mutualCoeffs.dcMutualResistance;
            fitData.frequencies = frequencies;
            
            double bestError = DBL_MAX;
            double initialState = 1.0;
            std::vector<double> bestCoeffs;
            
            for (size_t loopIndex = 0; loopIndex < loopIterations; ++loopIndex) {
                double coefficients[numberUnknowns];
                for (size_t idx = 0; idx < numberUnknowns; ++idx) {
                    coefficients[idx] = initialState;
                }
                // Initialize inductances to small positive values
                coefficients[1] = 1e-7;
                coefficients[3] = 1e-8;
                coefficients[5] = 1e-9;
                
                double opts[5], info[10];
                opts[0] = 1e-03;
                opts[1] = 1e-20;
                opts[2] = 1e-20;
                opts[3] = 1e-20;
                opts[4] = 1e-17;
                
                double targetValues[numberElements];
                for (size_t idx = 0; idx < numberElements; ++idx) {
                    targetValues[idx] = mutualResistances[idx];
                }
                
                eigen_levmar_dif(mutual_resistance_ladder_func, coefficients, targetValues, 
                                 numberUnknowns, numberElements, 5000, opts, info, NULL, NULL,
                                 static_cast<void*>(&fitData));
                
                // Calculate fitting error
                double errorAverage = 0;
                for (size_t idx = 0; idx < numberElements; ++idx) {
                    double modeled = mutual_resistance_ladder_model(coefficients, frequencies[idx], 
                                                                    mutualCoeffs.dcMutualResistance);
                    double target = mutualResistances[idx];
                    // Use relative error for non-zero values, absolute for near-zero
                    if (std::abs(target) > 1e-6) {
                        errorAverage += std::abs(target - modeled) / std::abs(target);
                    } else {
                        errorAverage += std::abs(target - modeled);
                    }
                }
                errorAverage /= numberElements;
                initialState /= 10;
                
                if (errorAverage < bestError) {
                    bestError = errorAverage;
                    bestCoeffs.clear();
                    for (size_t idx = 0; idx < numberUnknowns; ++idx) {
                        bestCoeffs.push_back(coefficients[idx]);
                    }
                }
            }
            
            mutualCoeffs.coefficients = bestCoeffs;
            allMutualCoeffs.push_back(mutualCoeffs);
        }
    }
    
    return allMutualCoeffs;
}


std::shared_ptr<CircuitSimulatorExporterModel> CircuitSimulatorExporterModel::factory(CircuitSimulatorExporterModels programName){
    if (programName == CircuitSimulatorExporterModels::SIMBA) {
        return std::make_shared<CircuitSimulatorExporterSimbaModel>();
    }
    else if (programName == CircuitSimulatorExporterModels::NGSPICE) {
        return std::make_shared<CircuitSimulatorExporterNgspiceModel>();
    }
    else if (programName == CircuitSimulatorExporterModels::LTSPICE) {
        return std::make_shared<CircuitSimulatorExporterLtspiceModel>();
    }
    else if (programName == CircuitSimulatorExporterModels::PLECS) {
        return std::make_shared<CircuitSimulatorExporterPlecsModel>();
    }
    else if (programName == CircuitSimulatorExporterModels::NL5) {
        // ABT #120.1: was missing — NL5 is in the enum with a full exporter class,
        // but the factory threw "Unknown program" for it.
        return std::make_shared<CircuitSimulatorExporterNl5Model>();
    }
    else
        throw ModelNotAvailableException("Unknown Circuit Simulator program, available options are: {SIMBA, NGSPICE, LTSPICE, PLECS, NL5}");
}

std::optional<CoreLossReferenceFlux> CircuitSimulatorExporter::core_loss_reference_flux(Magnetic magnetic, const std::optional<OperatingPoint>& operatingPoint,
                                                                                      std::optional<double> magneticFluxDensityAcPeak) {
    // ABT #2522 (Alf, 2026-11-26): the flux a non-square-law core loss is exported at, from the design's operating
    // point or given by the caller; never both (which one would win is not for the exporter to guess), never a default.
    if (operatingPoint && magneticFluxDensityAcPeak) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Circuit export of " + magnetic.get_reference() +
                                    ": both an operating point and a core-loss reference flux density were given; pass one");
    }
    if (magneticFluxDensityAcPeak) {
        if (!(magneticFluxDensityAcPeak.value() > 0) || !std::isfinite(magneticFluxDensityAcPeak.value())) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Circuit export of " + magnetic.get_reference() +
                                        ": the core-loss reference flux density must be a positive AC peak in T, got " + std::to_string(magneticFluxDensityAcPeak.value()));
        }
        CoreLossReferenceFlux reference;
        reference.origin = CoreLossReferenceFluxOrigin::CALLER;
        reference.magneticFluxDensityAcPeak = magneticFluxDensityAcPeak.value();
        return reference;
    }
    if (!operatingPoint) {
        return std::nullopt;
    }
    // MKF's magnetizing flux density for the operating point, at the DC-biased permeability, read as the core-loss
    // models read it: AC peak = processed peak minus offset, at the excitation's switching frequency.
    OperatingPoint evaluated = operatingPoint.value();
    auto magneticFluxDensity = MagnetizingInductance().calculate_inductance_and_magnetic_flux_density(magnetic, &evaluated).second;
    if (!magneticFluxDensity.get_processed() || !magneticFluxDensity.get_processed()->get_peak()) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Circuit export of " + magnetic.get_reference() + ": MKF's flux density for the operating point has no processed peak");
    }
    if (evaluated.get_excitations_per_winding().empty()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Circuit export of " + magnetic.get_reference() + ": the operating point has no excitation");
    }
    CoreLossReferenceFlux reference;
    reference.origin = CoreLossReferenceFluxOrigin::OPERATING_POINT;
    // A line-cycle record (switching cycles riding on a line-frequency swing, e.g. a 50 Hz active front end switched at
    // 8 kHz; Alf, 2026-11-26): the reference is the switching ripple at the line-current peak, not the line envelope.
    // The record is split as the core losses split it (CoreLossesModel::split_into_switching_cycles); the cycle at the
    // peak is the one with the largest cycle-averaged flux (the cycles are mirrored to a non-negative offset), and its
    // half peak-to-peak and offset are the reference. Its frequency is the record's mean cycle frequency, the number
    // of cycles over their total duration (Alf, 2026-11-27): one cycle's 1 / T_k is quantized by the samples (12 or 13
    // samples, 8533 or 7877 Hz, on the drives AFE record whose mean is 7.95 kHz).
    OperatingPointExcitation excitation = evaluated.get_excitations_per_winding()[0];
    excitation.set_magnetic_flux_density(magneticFluxDensity);
    auto record = CoreLossesModel::split_into_switching_cycles_shared(excitation);
    double acPeak;
    if (record) {
        if (record->cycles.empty()) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Circuit export of " + magnetic.get_reference() +
                                       ": the operating point's line-cycle record splits into no switching cycle");
        }
        size_t peakCycle = 0;
        for (size_t cycleIndex = 0; cycleIndex < record->cycles.size(); ++cycleIndex) {
            if (record->cycles[cycleIndex].get_magnetic_flux_density()->get_processed()->get_average().value() >
                record->cycles[peakCycle].get_magnetic_flux_density()->get_processed()->get_average().value()) {
                peakCycle = cycleIndex;
            }
        }
        const auto& cycle = record->cycles[peakCycle];
        const auto processed = cycle.get_magnetic_flux_density()->get_processed().value();
        acPeak = processed.get_peak_to_peak().value() / 2;
        double recordCyclesDuration = 0;
        for (auto duration : record->durations) {
            recordCyclesDuration += duration;
        }
        if (!(recordCyclesDuration > 0) || !std::isfinite(recordCyclesDuration)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Circuit export of " + magnetic.get_reference() +
                                       ": the operating point's switching cycles last " + std::to_string(recordCyclesDuration) + " s in total");
        }
        reference.frequency = static_cast<double>(record->durations.size()) / recordCyclesDuration;
        reference.magneticFluxDensityDcBias = processed.get_offset();
        reference.lineFrequency = excitation.get_frequency();
    }
    else {
        double offset = magneticFluxDensity.get_processed()->get_offset();
        // Half the swing, whatever the sign of the bias (ABT #2718, #3765).
        acPeak = WaveformProcessor::calculate_ac_amplitude(magneticFluxDensity);
        reference.frequency = Inputs::get_switching_frequency(evaluated.get_excitations_per_winding()[0]);
        reference.magneticFluxDensityDcBias = offset;
    }
    if (!(acPeak > 0) || !std::isfinite(acPeak)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Circuit export of " + magnetic.get_reference() +
                                    ": the operating point's AC flux density amplitude is " + std::to_string(acPeak) + " T; a core-loss reference needs an AC excitation");
    }
    reference.magneticFluxDensityAcPeak = acPeak;
    return reference;
}

std::string CircuitSimulatorExporter::export_magnetic_as_subcircuit(Magnetic magnetic, double frequency, double temperature, std::optional<std::string> outputFilename, std::optional<std::string> filePathOrFile, CircuitSimulatorExporterCurveFittingModes mode,
                                                                    std::optional<OperatingPoint> operatingPoint, std::optional<double> coreLossReferenceFluxDensity) {
    auto coreLossReference = core_loss_reference_flux(magnetic, operatingPoint, coreLossReferenceFluxDensity);
    auto result = _model->export_magnetic_as_subcircuit(magnetic, frequency, temperature, filePathOrFile, mode, coreLossReference);
    if (outputFilename) {
        std::ofstream o(outputFilename.value());
        o << std::setw(2) << result << std::endl;
    }
    return result;
}

std::string CircuitSimulatorExporter::export_magnetic_as_symbol(Magnetic magnetic, std::optional<std::string> outputFilename, std::optional<std::string> filePathOrFile) {
    auto result = _model->export_magnetic_as_symbol(magnetic, filePathOrFile);
    if (outputFilename) {
        std::ofstream o(outputFilename.value());
        o << std::setw(2) << result << std::endl;
    }
    return result;
}


// Emit core loss network using R-L ladder topology for SPICE.
// The R-L ladder provides impedance that INCREASES with frequency:
// - At low frequency: L shorts out R, so total Z is low
// - At high frequency: L is open, so R dominates, Z is high
// This matches the behavior needed for core losses (higher losses at higher frequency).
// Coefficients are [R1, L1, R2, L2, R3, L3] from calculate_core_resistance_coefficients(),
// plus a trailing R0 (measured DC core resistance) when the size is odd.
// Fitted model (core_ladder_model): Z = R0 + L1 || (R1 + L2 || (R2 + L3 || R3))
std::string emit_core_ladder_spice(
    const std::vector<double>& coeffs, size_t numWindings) {

    if (coeffs.size() < 2) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Core-loss ladder has " + std::to_string(coeffs.size()) + " coefficients; it needs at least one [R, L] stage");
    }

    double dcResistance = 0;
    size_t stageCount = coeffs.size() / 2;
    if (coeffs.size() % 2 == 1) {
        dcResistance = coeffs.back();
        if (!(dcResistance >= 0) || !std::isfinite(dcResistance)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss ladder: its series resistance R0 is " + std::to_string(dcResistance) + " Ohm; it cannot be emitted");
        }
    }

    // ABT #2522: a stage that cannot be emitted is an export error. This used to END the ladder at the first
    // such stage (R <= 0, L <= 0, R > 1 MOhm or L > 1 H) without a word, so the netlist carried a different
    // network than the fitted one. Only non-positive or non-finite elements are refused: a large R or L is a
    // legitimate element of a network fitted to a parallel core resistance (kOhm to MOhm), and the ngspice
    // exporter checks the emitted network against MKF's core loss (check_core_shunt_network).
    std::vector<std::pair<double, double>> stages;
    for (size_t k = 0; k < stageCount; ++k) {
        double R = coeffs[k * 2];
        double L = coeffs[k * 2 + 1];
        if (!(R > 0) || !(L > 0) || !std::isfinite(R) || !std::isfinite(L)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss ladder stage " + std::to_string(k + 1) + " has R = " + std::to_string(R) + " Ohm, L = " +
                std::to_string(L) + " H; a non-positive or non-finite element cannot be emitted");
        }
        stages.push_back({R, L});
    }

    std::string s;
    s += "* Core loss R-L ladder (" + std::to_string(stages.size()) + " stages): Z = R0 + L1||(R1 + L2||(R2 + ...))\n";

    // Series R0 from the magnetizing node into the ladder
    std::string currentNode = "Node_R_Lmag_1";
    if (dcResistance > 0) {
        std::string firstLadderNode = stages.empty() ? "P1-" : "Node_Rcore_0";
        s += "Rcore0 " + currentNode + " " + firstLadderNode + " " + to_string_significant(dcResistance) + "\n";
        currentNode = firstLadderNode;
    }

    for (size_t k = 0; k < stages.size(); ++k) {
        auto [R, L] = stages[k];
        std::string kk = std::to_string(k + 1);
        std::string nextNode = (k + 1 == stages.size()) ? "P1-" : ("Node_Rcore_" + std::to_string(k + 1));
        // L_k in parallel with (R_k + rest): L from this node to P1-
        s += "Lcore" + kk + " " + currentNode + " P1- " + to_string_significant(L) + "\n";
        // R_k in the series path towards the next stage (or P1- for the last)
        s += "Rcore" + kk + " " + currentNode + " " + nextNode + " " + to_string_significant(R) + "\n";
        currentNode = nextNode;
    }

    return s;
}

// Emit core loss network using Rosano topology for SPICE.
// Stages in series from Node_R_Lmag_1 to P1-:
//   Stage 1 (R):    R1 — pure resistance
//   Stages 2..n+1 (RL): Lk || R(k+1) — inductor in parallel with resistor (n >= 1 cells)
//   Last stage (RLC): Lc || (Rc + Cc) — inductor in parallel with resistor-capacitor series
// Coefficients are [R1, R2, L1, ..., R(n+1), Ln, Rc, Lc, Cc]: the classic [R1, R2, L1, R3, L2, C1] from
// calculate_core_resistance_coefficients(ROSANO) is n = 1; calculate_core_shunt_network may fit more cells (ABT #2522).
// An odd size [R1, R2, L1, ..., R(n+1), Ln] is the RL network calculate_core_shunt_network returns when the RLC
// stage's capacitor sits at its bound (rosanoCapacitanceSignificance): n RL cells, the last one closing to P1-.
std::string emit_core_rosano_spice(
    const std::vector<double>& coeffs, size_t numWindings) {

    bool rlcStage = coeffs.size() % 2 == 0;
    if (rlcStage ? coeffs.size() < 6 : coeffs.size() < 3) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Core-loss Rosano network has " + std::to_string(coeffs.size()) + " coefficients; it needs 4 + 2n (n >= 1 RL cells and the RLC stage) or 1 + 2n (n >= 1 RL cells)");
    }

    // The network can only be terminated to P1- (ground) through the RLC
    // stage (Lc || (Rc+Cc)). Every coefficient must be finite and positive
    // for the R + RL + RLC topology to be well-formed. If the fit is
    // degenerate, DO NOT close the branch with the old `Rcore_gnd .. 1e-6`
    // fallback: with stages 1/2 also skipped that dropped a ~1 uOhm resistor
    // straight across Node_R_Lmag_1..P1- and SHORTED the magnetizing
    // inductance (ABT #120.3). Nor omit the branch silently (it used to
    // return "", leaving a lossless core): throw (ABT #2522).
    for (auto coefficient : coeffs) {
        if (!std::isfinite(coefficient) || coefficient <= 0) {
            // ABT #2522: an export error, not a silently omitted core-loss branch.
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Core-loss Rosano network holds a non-positive or non-finite element; it cannot be emitted");
        }
    }
    std::string s;
    if (!rlcStage) {
        size_t numberRlCells = (coeffs.size() - 1) / 2;
        s += "* Core loss Rosano network (R + " + std::to_string(numberRlCells) + " RL series stages; the RLC stage's capacitor at its bound, emitted as RL)\n";
        std::string prevNode = "Node_R_Lmag_1";
        std::string nextNode = "Node_core_s1";
        s += "Rcore_s1 " + prevNode + " " + nextNode + " " + to_string_significant(coeffs[0]) + "\n";
        prevNode = nextNode;
        for (size_t cell = 0; cell < numberRlCells; ++cell) {
            std::string stage = "s" + std::to_string(cell + 2);
            nextNode = cell + 1 == numberRlCells ? std::string("P1-") : "Node_core_" + stage;
            s += "Rcore_" + stage + " " + prevNode + " " + nextNode + " " + to_string_significant(coeffs[1 + 2 * cell]) + "\n";
            s += "Lcore_" + stage + " " + prevNode + " " + nextNode + " " + to_string_significant(coeffs[2 + 2 * cell]) + "\n";
            prevNode = nextNode;
        }
        return s;
    }
    size_t numberCells = (coeffs.size() - 4) / 2;
    double Rc = coeffs[1 + 2 * numberCells];
    double Lc = coeffs[2 + 2 * numberCells];
    double Cc = coeffs[3 + 2 * numberCells];

    if (numberCells == 1) {
        s += "* Core loss Rosano network (R + RL + RLC series stages)\n";
    }
    else {
        s += "* Core loss Rosano network (R + " + std::to_string(numberCells) + " RL + RLC series stages)\n";
    }

    // Stage 1 (R): series R from core node
    std::string prevNode = "Node_R_Lmag_1";
    std::string nextNode = "Node_core_s1";
    s += "Rcore_s1 " + prevNode + " " + nextNode + " " + to_string_significant(coeffs[0]) + "\n";
    prevNode = nextNode;

    // RL stages: Lk || R(k+1) between prevNode and nextNode
    for (size_t cell = 0; cell < numberCells; ++cell) {
        std::string stage = "s" + std::to_string(cell + 2);
        nextNode = "Node_core_" + stage;
        // R path
        s += "Rcore_" + stage + " " + prevNode + " " + nextNode + " " + to_string_significant(coeffs[1 + 2 * cell]) + "\n";
        // L in parallel (same two nodes)
        s += "Lcore_" + stage + " " + prevNode + " " + nextNode + " " + to_string_significant(coeffs[2 + 2 * cell]) + "\n";
        prevNode = nextNode;
    }

    // RLC stage: Lc || (Rc + Cc) between prevNode and ground
    std::string stage = "s" + std::to_string(numberCells + 2);
    // Lc path: prevNode to ground
    s += "Lcore_" + stage + " " + prevNode + " P1- " + to_string_significant(Lc) + "\n";
    // Rc + Cc path (in series): prevNode → Rc → Cc → ground
    s += "Rcore_" + stage + " " + prevNode + " Node_core_" + stage + "c " + to_string_significant(Rc) + "\n";
    s += "Ccore_" + stage + " Node_core_" + stage + "c P1- " + to_string_significant(Cc) + "\n";

    return s;
}

std::string emit_winding_ladder_spice(const std::vector<double>& coefficients, const std::string& is,
                                      const std::string& topNode, double topAngularFrequency, double dcResistance) {
    if (coefficients.size() < 2 || coefficients.size() % 2 != 0) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Winding " + is + " AC-resistance ladder has " + std::to_string(coefficients.size()) + " coefficients; it needs [R, L] pairs");
    }
    std::string s;
    size_t numStages = coefficients.size() / 2;
    for (size_t stage = 1; stage < numStages; ++stage) {
        if (topAngularFrequency * coefficients[stage * 2 + 1] < windingLadderShortFraction * dcResistance) {
            s += "* Winding " + is + " AC-resistance ladder: rung " + std::to_string(stage) + " (L = " +
                 to_string_round_trip(coefficients[stage * 2 + 1]) + " H) is a short over the fit window; the ladder ends there\n";
            numStages = stage;
            break;
        }
    }
    s += "Rdc" + is + " " + topNode + " Node_Lladder_" + is + "_0 {Rdc_" + is + "_Value}\n";
    for (size_t stage = 0; stage < numStages; ++stage) {
        std::string stageNode = "Node_Lladder_" + is + "_" + std::to_string(stage);
        std::string nextNode = (stage + 1 == numStages) ? ("Node_R_Lmag_" + is) : ("Node_Lladder_" + is + "_" + std::to_string(stage + 1));
        s += "Lladder" + is + "_" + std::to_string(stage) + " " + stageNode + " Node_R_Lmag_" + is + " " +
             to_string_round_trip(coefficients[stage * 2 + 1]) + "\n";
        s += "Rladder" + is + "_" + std::to_string(stage) + " " + stageNode + " " + nextNode + " " +
             to_string_round_trip(coefficients[stage * 2]) + "\n";
    }
    return s;
}

// Emit Rosano winding AC-resistance network for SPICE.
// Topology: Z = Rdc + (R1||L1) + (R2||L2) + ... + (R6||L6)  [flat series of parallel R||L cells]
// Rdc is emitted separately. Each cell Rk||Lk sits between two successive nodes.
// coefficients: [R1, L1, R2, L2, ..., R6, L6]
std::string emit_winding_rosano_spice(
    const std::vector<double>& coeffs,
    const std::string& is,
    double dcResistance) {

    if (coeffs.size() < 2) return "";

    // Check if RLC model was used (marker flag appended as last element)
    bool useRLC = false;
    size_t actualCoeffCount = coeffs.size();
    if (actualCoeffCount > 0 && coeffs.back() == 1.0) {
        useRLC = true;
        actualCoeffCount--;
    } else if (actualCoeffCount > 0 && coeffs.back() == 0.0) {
        actualCoeffCount--;
    }

    size_t nStages;
    if (useRLC) {
        nStages = (actualCoeffCount - 1) / 2;  // 5 RL stages + 1 RLC stage
    } else {
        nStages = actualCoeffCount / 2;
    }

    std::string s;
    s += "* Rosano winding AC loss network (" + std::to_string(nStages) + " stages, " +
         (useRLC ? "RLC" : "RL") + " model)\n";

    // Rdc in series (R_0 in Rosano's notation)
    s += "Rdc" + is + " P" + is + "+ Node_Rdc_" + is + " " + to_string_significant(dcResistance) + "\n";

    std::string prevNode = "Node_Rdc_" + is;
    for (size_t k = 0; k < nStages; ++k) {
        double Rk = coeffs[2 * k];
        double Lk = coeffs[2 * k + 1];
        std::string ks = std::to_string(k + 1);
        bool isLastStage = (k == nStages - 1);
        std::string nextNode = isLastStage ? "Node_R_Lmag_" + is : ("Node_Rw_" + is + "_" + ks);

        if (useRLC && isLastStage) {
            // RLC stage: R || (L + C series)
            double Ck = coeffs[actualCoeffCount - 1];
            if (Rk > 0 && Lk > 0 && Ck > 0) {
                s += "Rw" + is + "_" + ks + " " + prevNode + " " + nextNode + " " + to_string_significant(Rk) + "\n";
                s += "Lw" + is + "_" + ks + " " + prevNode + " Node_Lw_" + is + "_" + ks + " " + to_string_significant(Lk) + "\n";
                s += "Cw" + is + "_" + ks + " Node_Lw_" + is + "_" + ks + " " + nextNode + " " + to_string_significant(Ck) + "\n";
            } else {
                s += "Rwshort" + is + "_" + ks + " " + prevNode + " " + nextNode + " 1e-9\n";
            }
        } else {
            // RL stage: R || L
            if (Rk > 0 && Lk > 0) {
                s += "Rw" + is + "_" + ks + " " + prevNode + " " + nextNode + " " + to_string_significant(Rk) + "\n";
                s += "Lw" + is + "_" + ks + " " + prevNode + " " + nextNode + " " + to_string_significant(Lk) + "\n";
            } else {
                s += "Rwshort" + is + "_" + ks + " " + prevNode + " " + nextNode + " 1e-9\n";
            }
        }
        prevNode = nextNode;
    }
    return s;
}



// =============================================================================
// MUTUAL RESISTANCE AUXILIARY WINDING NETWORK
// Based on Hesterman (2020) "Mutual Resistance" paper.
//
// Implements the mutual resistance model using auxiliary windings coupled
// to the physical windings. Each winding pair has an auxiliary winding
// network that models the cross-coupling AC losses.
//
// Circuit topology for each winding pair (i, j):
//   Physical winding i (Lmag_i) is coupled to auxiliary winding LA_ij
//   Physical winding j (Lmag_j) is coupled to auxiliary winding LA_ij
//   Shunt resistor RA_ij on auxiliary winding dissipates mutual losses
//
// The coupling coefficients determine how the mutual resistance varies
// with frequency based on the fitted R-L ladder coefficients.
// =============================================================================

std::string emit_mutual_resistance_network_spice(
    const std::vector<CircuitSimulatorExporter::MutualResistanceCoefficients>& mutualCoeffs,
    double magnetizingInductance,
    size_t numWindings) {
    
    if (mutualCoeffs.empty() || numWindings < 2) {
        return "";  // No mutual resistance to model
    }

    // The auxiliary-winding mutual-resistance model couples an extra inductor LA_ij (k=0.1)
    // into BOTH magnetizing inductors of every winding pair. For a 2-winding transformer the
    // resulting coupled-inductor system {Lmag_1, Lmag_2, LA_12} is small and positive-definite,
    // so ngspice solves it. For n >= 3 windings the pairs share the magnetizing inductors
    // (LA_12 and LA_13 both couple Lmag_1) but carry NO direct LA-LA coupling, so ngspice sees a
    // single coupled system whose K matrix is INCOMPLETE (the missing entries are implicitly 0)
    // and NOT positive definite -> the transient collapses ("Timestep too small"). The mutual
    // (cross-coupling) resistance is a SECOND-ORDER loss term; the dominant per-winding self AC
    // resistance (Rdc + ladder) is emitted separately and is unaffected. Rather than emit an
    // unsimulatable deck, skip this term for n >= 3 and say so loudly. (A PD-safe behavioural
    // current-controlled implementation that keeps the term for n >= 3 is follow-up — abt #50.)
    if (numWindings >= 3) {
        return "\n* ==== MUTUAL RESISTANCE NETWORK: SKIPPED ====\n"
               "* Skipped for " + std::to_string(numWindings) + "-winding transformer: the "
               "auxiliary-winding (Hesterman 2020) coupled-inductor realization yields a "
               "non-positive-definite\n* coupled-L matrix in ngspice for >=3 windings (incomplete "
               "LA-LA K couplings). The dominant per-winding\n* self AC resistance is still "
               "modelled; only the second-order cross-coupling loss term is omitted.\n";
    }

    std::string s;
    s += "\n* ==== MUTUAL RESISTANCE NETWORK ====\n";
    s += "* Based on Hesterman (2020) - Auxiliary windings for cross-coupling losses\n";
    s += "* Power: P = R11*I1^2 + R22*I2^2 + 2*R12*I1*I2*cos(theta)\n\n";
    
    for (const auto& mc : mutualCoeffs) {
        size_t i = mc.windingIndex1 + 1;  // 1-indexed
        size_t j = mc.windingIndex2 + 1;
        std::string ij = std::to_string(i) + std::to_string(j);
        
        // Check if we have valid coefficients
        if (mc.coefficients.size() < 2) {
            continue;
        }
        
        // Determine the coupling polarity based on DC mutual resistance sign
        // Positive R12: reduces losses when currents oppose (typical transformer)
        // Negative R12: increases losses
        double sign = (mc.dcMutualResistance >= 0) ? 1.0 : -1.0;
        
        s += "* Mutual resistance R" + ij + " (dc=" + to_string(mc.dcMutualResistance, 6) + " Ohm)\n";
        
        // Create auxiliary winding network with R-L ladder
        // The auxiliary winding models the frequency-dependent mutual resistance
        // Topology: series of (L || R) stages
        size_t numStages = mc.coefficients.size() / 2;
        
        // First, create the auxiliary winding with the same inductance as Lmag
        // This auxiliary winding is coupled to both physical windings
        s += "LA_" + ij + " Node_LA_" + ij + "_in Node_LA_" + ij + "_out " + to_string_significant(magnetizingInductance) + "\n";
        
        // Add shunt resistor network on auxiliary winding to model losses
        std::string lastNode = "Node_LA_" + ij + "_out";
        for (size_t stage = 0; stage < numStages; ++stage) {
            double R = std::abs(mc.coefficients[stage * 2]);
            double L = mc.coefficients[stage * 2 + 1];
            std::string sk = std::to_string(stage);
            
            // Validate values
            if (R <= 0 || R > 1e6 || L <= 0 || L > 1) {
                continue;
            }
            
            std::string nodeR = "Node_Rmut_" + ij + "_" + sk;
            
            // L in parallel with R-chain
            s += "Lmut_" + ij + "_" + sk + " " + lastNode + " " + nodeR + " " + to_string_significant(L) + "\n";
            // R in series to next stage
            if (stage == numStages - 1) {
                // Last stage connects to ground
                s += "Rmut_" + ij + "_" + sk + " " + nodeR + " 0 " + to_string_significant(R) + "\n";
            } else {
                s += "Rmut_" + ij + "_" + sk + " " + nodeR + " Node_Rmut_" + ij + "_" + std::to_string(stage + 1) + " " + to_string_significant(R) + "\n";
            }
            
            lastNode = nodeR;
        }
        
        // Connect auxiliary winding input to ground (forms the load)
        s += "Rmut_" + ij + "_gnd Node_LA_" + ij + "_in 0 1e9\n";  // High-Z to avoid DC path
        
        // Coupling coefficients for auxiliary winding
        // The auxiliary winding is loosely coupled to both physical windings
        // The coupling determines how current in each winding induces loss in the auxiliary
        double kBase = 0.1;  // Base coupling - small for loose coupling
        
        // Scale by sqrt of ratio to balance energy transfer
        double k_i_aux = sign * kBase;
        double k_j_aux = sign * kBase;
        
        // Clamp coupling to valid range (-1, 1)
        k_i_aux = std::max(-0.99, std::min(0.99, k_i_aux));
        k_j_aux = std::max(-0.99, std::min(0.99, k_j_aux));
        
        s += "KA_" + std::to_string(i) + "_" + ij + " Lmag_" + std::to_string(i) + " LA_" + ij + " " + to_string(k_i_aux, 6) + "\n";
        s += "KA_" + std::to_string(j) + "_" + ij + " Lmag_" + std::to_string(j) + " LA_" + ij + " " + to_string(k_j_aux, 6) + "\n";

        s += "\n";
    }

    return s;
}


std::string emit_mutual_resistance_behavioural_spice(
    const std::vector<CircuitSimulatorExporter::MutualResistanceCoefficients>& mutualCoeffs,
    size_t numWindings,
    double frequency) {

    if (mutualCoeffs.empty() || numWindings < 2) {
        return "";  // No winding pair to couple
    }

    // PD-safe behavioural realization of the cross-coupling (mutual) resistance loss for
    // n>=2 windings (abt #50/#72/#76). The auxiliary-winding (Hesterman 2020) model couples an
    // extra inductor into TWO magnetizing inductors at once; for n>=3 the shared-but-
    // uncoupled auxiliaries leave the coupled-L matrix non-positive-definite and ngspice
    // collapses ("Timestep too small"), so it was skipped, and for n==2 the emitted ladder did
    // not reproduce its own fitted model (DC impedance was the last-stage R, not
    // dcMutualResistance — abt #76). Here each winding i instead
    // carries a series voltage drop sum_{j!=i} R_ij*I_j realized with LINEAR current-
    // controlled voltage sources (H), so NO inductor and NO coupling is added: the Lmag
    // coupled-L matrix is byte-identical to the no-mutual case and stays positive-definite.
    //
    //   * Vsns_<i>      : a 0 V sense source, so i(Vsns_<i>) = the winding-i terminal current
    //   * Hmut_<i>_<j>  : a CCVS = R_ij * i(Vsns_<j>), chained in series into the drop
    // R_ij is the PURELY RESISTIVE mutual resistance at the export frequency (the real part
    // of the fitted ladder impedance, mutual_resistance_real_at). Using a scalar resistance
    // rather than the raw R-L ladder keeps the loss WITHOUT the ladder's reactance, which
    // would otherwise add a spurious series inductance and detune the winding — the reactive
    // coupling already lives in the Lmag K statements. The winding emission routes
    // P<i>+ -> Vsns_<i> -> H chain -> Node_Wtop_<i> -> Rdc. Power: the H drop in winding i
    // absorbs (R_ij*I_j)*I_i and in winding j absorbs (R_ij*I_i)*I_j — the full
    // 2*R_ij*I_i*I_j Hesterman cross term, at the winding terminals.

    // Per receiver winding (0-indexed): list of (driving winding, signed R_ij) drops.
    std::vector<std::vector<std::pair<size_t, double>>> drops(numWindings);

    std::string s;
    s += "\n* ==== MUTUAL RESISTANCE NETWORK (PD-safe behavioural, n>=2) ====\n";
    s += "* Cross-coupling loss sum_{i!=j} R_ij*I_i*I_j via linear current-controlled\n";
    s += "* voltage sources (no inductors, no coupling) so the Lmag matrix stays\n";
    s += "* positive-definite. R_ij is the mutual resistance at the export\n";
    s += "* frequency (real part of the fitted ladder; the reactance lives in the K's).\n\n";

    for (const auto& mc : mutualCoeffs) {
        if (mc.coefficients.size() < 2) {
            continue;
        }
        if (mc.windingIndex1 >= numWindings || mc.windingIndex2 >= numWindings ||
            mc.windingIndex1 == mc.windingIndex2) {
            continue;
        }
        size_t i = mc.windingIndex1;   // 0-indexed
        size_t j = mc.windingIndex2;
        // Mutual resistance (signed) at the export frequency, evaluated with the SAME
        // model the coefficients were fitted to (mutual_resistance_ladder_model). This is
        // a pure scalar resistance carrying the DC term and the correct sign — no ladder,
        // so no spurious reactance (that reactive coupling already lives in the K's).
        if (mc.coefficients.size() < 6) {
            continue;  // the fit always emits 6 coefficients; skip a malformed pair
        }
        double rij = mutual_resistance_ladder_model(
            const_cast<double*>(mc.coefficients.data()), frequency, mc.dcMutualResistance);
        if (!std::isfinite(rij) || rij == 0.0) {
            continue;
        }
        s += "* Mutual R" + std::to_string(i + 1) + std::to_string(j + 1) +
             " = " + to_string(rij, 9) + " Ohm @ " + to_string(frequency, 1) + " Hz\n";
        drops[i].emplace_back(j, rij);
        drops[j].emplace_back(i, rij);
    }

    // Per-winding series sense (Vsns) + a chain of CCVS drops (Hmut), routing P<k>+ into
    // the Node_Wtop_<k> node the winding emission consumes. Every winding gets a
    // Node_Wtop_<k> (a straight 0 V wire when it has no mutual term) so the winding side
    // never references an undefined node.
    for (size_t k = 0; k < numWindings; ++k) {
        std::string ks = std::to_string(k + 1);
        s += "Vsns_" + ks + " P" + ks + "+ Node_Wsns_" + ks + " 0\n";
        const auto& kdrops = drops[k];
        if (kdrops.empty()) {
            s += "Vwire_" + ks + " Node_Wsns_" + ks + " Node_Wtop_" + ks + " 0\n";
            continue;
        }
        std::string node = "Node_Wsns_" + ks;
        for (size_t d = 0; d < kdrops.size(); ++d) {
            std::string otherS = std::to_string(kdrops[d].first + 1);
            std::string next = (d + 1 == kdrops.size())
                                   ? ("Node_Wtop_" + ks)
                                   : ("Node_Hmut_" + ks + "_" + std::to_string(d));
            s += "Hmut_" + ks + "_" + otherS + " " + node + " " + next + " Vsns_" + otherS +
                 " " + to_string_significant(kdrops[d].second) + "\n";
            node = next;
        }
    }
    s += "\n";
    return s;
}

// Stray/parasitic capacitance network (positive 3-capacitor / pi-model). Shared verbatim by the
// ngspice and LTspice exporters — the caps are plain `C…` terminal elements with identical syntax
// in both. See the header for the model rationale.
std::string emit_stray_capacitance_spice(const Coil& coil, const Core& core,
                                         double magnetizingInductance, size_t numWindings) {
    auto& settings = Settings::GetInstance();
    if (!settings.get_circuit_simulator_include_stray_capacitance() || !coil.get_turns_description()) {
        return "";
    }
    // ABT #948: the core is part of the winding's SELF capacitance, not just of the
    // inter-winding path. Every turn faces the ferrite across its own enamel and whatever gap
    // the coil geometry gives it; the core is a floating conductor that couples all of them
    // (StrayCapacitance::calculate_winding_to_core_self_energy). Omitting it left the exported
    // netlist with the turn-to-turn chain alone, which is ~C_tt/(N-1) -- a term that SHRINKS
    // with turn count where the measured self-capacitance grows with it. See the header.
    StrayCapacitance strayCapacitanceModel;
    auto capAmongWindings = strayCapacitanceModel.calculate_capacitance(coil, core).get_capacitance_among_windings();
    if (!capAmongWindings) {
        return "";
    }
    // Second pass at the self-resonance the first pass implies, so the core image factor reads
    // the core material's permittivity where the capacitance actually acts (identical in intent
    // to Impedance::calculate_self_resonant_frequency's refine; here the real gapped magnetizing
    // inductance is already in hand, so it is used directly instead of the air-cored estimate).
    // The factor is slow in frequency, so one refinement is enough; a non-finite or non-positive
    // estimate simply leaves the first pass (image factor 1) in place.
    if (magnetizingInductance > 0 && !coil.get_functional_description().empty()) {
        const std::string& firstWindingName = coil.get_functional_description()[0].get_name();
        const auto& firstPass = capAmongWindings.value();
        if (firstPass.contains(firstWindingName) && firstPass.at(firstWindingName).contains(firstWindingName)) {
            double firstPassSelfCapacitance = firstPass.at(firstWindingName).at(firstWindingName);
            if (std::isfinite(firstPassSelfCapacitance) && firstPassSelfCapacitance > 0) {
                double resonanceEstimate = 1.0 / (2.0 * std::numbers::pi *
                    std::sqrt(magnetizingInductance * firstPassSelfCapacitance));
                if (std::isfinite(resonanceEstimate) && resonanceEstimate > 0) {
                    auto refined = strayCapacitanceModel.calculate_capacitance(coil, core, resonanceEstimate)
                                       .get_capacitance_among_windings();
                    if (refined) {
                        capAmongWindings = refined;
                    }
                }
            }
        }
    }
    const auto& capMap = capAmongWindings.value();
    const auto& fd = coil.get_functional_description();
    std::string capString = "\n* ==== STRAY CAPACITANCE NETWORK ====\n";
    capString += "* Per-winding self-capacitance (self-resonance) + inter-winding\n";
    capString += "* capacitance (CM coupling), lumped positive caps from StrayCapacitance.\n";
    bool emittedAny = false;
    for (size_t a = 0; a < numWindings; ++a) {
        std::string an = fd[a].get_name();
        std::string as = std::to_string(a + 1);
        if (capMap.contains(an) && capMap.at(an).contains(an)) {
            double cself = capMap.at(an).at(an);
            if (std::isfinite(cself) && cself > 0) {
                capString += "Cself_" + as + " P" + as + "+ P" + as + "- " + to_string_significant(cself) + "\n";
                emittedAny = true;
            }
        }
        for (size_t b = a + 1; b < numWindings; ++b) {
            std::string bn = fd[b].get_name();
            if (capMap.contains(an) && capMap.at(an).contains(bn)) {
                double cinter = capMap.at(an).at(bn);
                if (std::isfinite(cinter) && cinter > 0) {
                    capString += "Cwind_" + as + "_" + std::to_string(b + 1) +
                                 " P" + as + "+ P" + std::to_string(b + 1) + "+ " +
                                 to_string_significant(cinter) + "\n";
                    emittedAny = true;
                }
            }
        }
    }
    return emittedAny ? capString : "";
}




// Strip leading/trailing whitespace (and CR) in place.
static void trim_inplace(std::string& s) {
    size_t start = 0;
    while (start < s.size() && (static_cast<unsigned char>(s[start]) <= 32)) ++start;
    size_t end = s.size();
    while (end > start && (static_cast<unsigned char>(s[end - 1]) <= 32)) --end;
    if (start > 0 || end < s.size()) {
        s = s.substr(start, end - start);
    }
}

// Decide whether a CSV line should be ignored entirely (blank or comment).
// Comment prefixes accepted: '#', '!', '*' (SPICE), "//".
static bool is_skippable_csv_line(const std::string& line) {
    if (line.empty()) return true;
    size_t i = 0;
    while (i < line.size() && static_cast<unsigned char>(line[i]) <= 32) ++i;
    if (i == line.size()) return true;
    char c = line[i];
    if (c == '#' || c == '!' || c == '*') return true;
    if (c == '/' && i + 1 < line.size() && line[i + 1] == '/') return true;
    return false;
}

// Strip a UTF-8 BOM (EF BB BF) if present at the start of the string.
static void strip_utf8_bom(std::string& s) {
    if (s.size() >= 3 &&
        static_cast<unsigned char>(s[0]) == 0xEF &&
        static_cast<unsigned char>(s[1]) == 0xBB &&
        static_cast<unsigned char>(s[2]) == 0xBF) {
        s.erase(0, 3);
    }
}

std::vector<std::string> CircuitSimulationReader::split_fields(const std::string& line, char separator) {
    // Mirrors getline(ss, token, separator) but treats a separator as literal
    // when it sits inside a double-quoted field or inside balanced parentheses.
    // Parenthesis-awareness is what keeps LTspice differential probes like
    // V(N009,d) from being split into two columns on a comma-separated file.
    // Separator ' ' (ABT #2374): runs of spaces, tabs and CRs; no empty field from leading, trailing or
    // repeated whitespace.
    const bool whitespaceRuns = separator == ' ';
    std::vector<std::string> fields;
    std::string current;
    bool inQuotes = false;
    int parenDepth = 0;
    for (char c : line) {
        if (c == '"') {
            inQuotes = !inQuotes;
            current.push_back(c);  // keep quotes; the caller strips surrounding ones
            continue;
        }
        if (!inQuotes) {
            if (c == '(') {
                parenDepth++;
            }
            else if (c == ')' && parenDepth > 0) {
                parenDepth--;
            }
        }
        const bool isSeparator = whitespaceRuns ? (c == ' ' || c == '\t' || c == '\r') : c == separator;
        if (isSeparator && !inQuotes && parenDepth == 0) {
            if (!whitespaceRuns || !current.empty()) {
                fields.push_back(current);
            }
            current.clear();
            continue;
        }
        current.push_back(c);
    }
    if (!whitespaceRuns || !current.empty()) {
        fields.push_back(current);
    }
    return fields;
}

std::string CircuitSimulationReader::unreadable_cell_message(const UnreadableCell& cell, const std::string& columnName) {
    return "Could not parse number on line " + std::to_string(cell.lineNumber) +
           ", column " + std::to_string(cell.columnNumber) + " (\"" + columnName + "\"): \"" + cell.token + "\"" +
           (cell.numericPrefixLength > 0 && cell.numericPrefixLength < cell.token.size()
                ? " (only \"" + cell.token.substr(0, cell.numericPrefixLength) + "\" is a number; "
                  "is the decimal separator a comma?)" : "");
}

bool CircuitSimulationReader::is_time_axis(const CircuitSimulationSignal& column) {
    return column.unreadableCells.empty() && can_be_time(column.data);
}

void CircuitSimulationReader::process_line(std::string line, char separator) {
    process_line_with_context(line, separator, 0);
}

void CircuitSimulationReader::process_line_with_context(const std::string& line, char separator, size_t lineNumber) {
    if (_columns.size() == 0) {
        // Header row: collect column names. Strip CR and surrounding quotes from each token.
        for (std::string token : split_fields(line, separator)) {
            // Strip CR anywhere in the token (handles CRLF files).
            token.erase(std::remove(token.begin(), token.end(), '\r'), token.end());
            // Strip surrounding quotes only (preserves quoted commas/separators within names).
            if (token.size() >= 2 && token.front() == '"' && token.back() == '"') {
                token = token.substr(1, token.size() - 2);
            }
            // Trim whitespace; many exports pad headers with spaces.
            trim_inplace(token);
            if (token.empty()) continue;
            CircuitSimulationSignal circuitSimulationSignal;
            circuitSimulationSignal.name = token;
            _columns.push_back(circuitSimulationSignal);
        }
    }
    else {
        size_t currentColumnIndex = 0;
        for (std::string token : split_fields(line, separator)) {
            // Same CR/quote/whitespace cleanup as the header so a stray CR in the
            // last field of a CRLF file does not break std::stod.
            token.erase(std::remove(token.begin(), token.end(), '\r'), token.end());
            if (token.size() >= 2 && token.front() == '"' && token.back() == '"') {
                token = token.substr(1, token.size() - 2);
            }
            trim_inplace(token);
            if (token.empty()) {
                // An empty cell means "no sample for this column on this row".
                // The column index must still advance, otherwise every later
                // value on the row lands in the wrong column.
                currentColumnIndex++;
                continue;
            }
            if (currentColumnIndex >= _columns.size()) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT,
                    "Data row " + std::to_string(lineNumber) +
                    " has more columns than the header (" +
                    std::to_string(_columns.size()) + ")");
            }
            // ABT #1624: the parse is locale-independent (std::stod follows the C locale, so a
            // process running under a decimal-comma locale read "0.001" as 0), and the whole token
            // must be the number: stod stopped at the first character it could not use and
            // returned the prefix, so a decimal-comma "0,001" was silently read as 0.
            // ABT #1695: no std::from_chars(double), which the WASM toolchain's libc++ (emscripten
            // 3.1.51, libc++ 17) does not provide. The token is first matched against the plain
            // decimal grammar [+-]digits[.digits][(e|E)[+-]digits] (at least one mantissa digit),
            // because the stream parsers differ between standard libraries (libc++ also reads hex
            // floats and "inf"); only a whole match is then converted, by a stream imbued with the
            // classic locale.
            size_t numberLength = 0;
            {
                size_t position = 0;
                auto isDigit = [&](size_t index) { return index < token.size() && token[index] >= '0' && token[index] <= '9'; };
                if (position < token.size() && (token[position] == '+' || token[position] == '-')) {
                    ++position;
                }
                size_t mantissaDigits = 0;
                while (isDigit(position)) { ++position; ++mantissaDigits; }
                if (position < token.size() && token[position] == '.') {
                    ++position;
                    while (isDigit(position)) { ++position; ++mantissaDigits; }
                }
                if (mantissaDigits > 0) {
                    numberLength = position;
                    if (position < token.size() && (token[position] == 'e' || token[position] == 'E')) {
                        size_t exponentPosition = position + 1;
                        if (exponentPosition < token.size() && (token[exponentPosition] == '+' || token[exponentPosition] == '-')) {
                            ++exponentPosition;
                        }
                        if (isDigit(exponentPosition)) {
                            while (isDigit(exponentPosition)) { ++exponentPosition; }
                            numberLength = exponentPosition;
                        }
                    }
                }
            }
            double value = std::numeric_limits<double>::quiet_NaN();
            bool parsed = false;
            if (numberLength == token.size()) {
                std::istringstream numberStream(token);
                numberStream.imbue(std::locale::classic());
                numberStream >> value;
                parsed = !numberStream.fail() && numberStream.peek() == std::char_traits<char>::eof();
            }
            if (!parsed || !std::isfinite(value)) {
                // ABT #2374 (Alf, 2026-11-13): only the columns the user maps are read, so a cell that is
                // not a number does not refuse the file. It is recorded, and its slot holds a quiet NaN
                // that nothing reads: an extraction whose period contains it throws with this cell.
                auto& column = _columns[currentColumnIndex];
                column.unreadableCells.push_back(
                    UnreadableCell{column.data.size(), lineNumber, currentColumnIndex + 1, token, numberLength});
                column.data.push_back(std::numeric_limits<double>::quiet_NaN());
                currentColumnIndex++;
                continue;
            }
            _columns[currentColumnIndex].data.push_back(value);
            currentColumnIndex++;
        }
    }
}

CircuitSimulationReader::CircuitSimulationReader(std::string filePathOrFile, bool forceFile) {
    char separator = '\0';
    std::string line;
    size_t lineNumber = 0;

    std::filesystem::path path = filePathOrFile;

    auto handle_line = [&](std::string& rawLine) {
        ++lineNumber;
        // Strip BOM on the very first line; harmless if absent.
        if (lineNumber == 1) {
            strip_utf8_bom(rawLine);
        }
        if (is_skippable_csv_line(rawLine)) {
            return;
        }
        if (separator == '\0') {
            separator = guess_separator(rawLine);
        }
        process_line_with_context(rawLine, separator, lineNumber);
    };

    if (path.has_parent_path() && !forceFile) {
        std::ifstream is(filePathOrFile);
        if (!is.is_open()) {
            if (!std::filesystem::exists(filePathOrFile)) {
                throw InvalidInputException(ErrorCode::MISSING_DATA,
                    "File not found: " + filePathOrFile);
            }
            throw InvalidInputException(ErrorCode::MISSING_DATA,
                "Could not open file (check permissions): " + filePathOrFile);
        }
        while (getline(is, line)) {
            handle_line(line);
        }
        is.close();
    }
    else {
        std::stringstream ss(filePathOrFile);
        while (std::getline(ss, line, '\n')) {
            handle_line(line);
        }
    }

    if (_columns.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "No columns found in input — the file may be empty, contain only comments, or use an unsupported separator");
    }

    _time = find_time(_columns);

    // NOTE: repeated consecutive timestamps (exports rounded to a few
    // significant figures) are NOT collapsed here. A file can carry several
    // acquisitions side by side, each with its own time column and its own
    // duplicate pattern — a global dedup keyed on the first time column
    // decimated every other acquisition's signals by the wrong pattern. The
    // dedup now happens in extract_waveform, per (time, signal) pair.
}

std::vector<std::string> CircuitSimulationReader::extract_column_names() {
    std::vector<std::string> names;
    for (auto column : _columns) {
        names.push_back(column.name);
    }

    return names;
}

bool CircuitSimulationReader::can_be_time(std::vector<double> data) {
    if (data.size() == 0) {
        throw std::invalid_argument("vector data cannot be empty");
    }
    if (data.size() == 1) {
        return false;
    }

    // Accept a monotonic non-decreasing axis. Time columns exported from
    // circuit simulators are frequently rounded to a few significant figures,
    // which yields repeated consecutive timestamps. Reject only a strictly
    // decreasing step (that is not a time axis), and require an overall
    // increase so a constant/zero column is never mistaken for time. Repeated
    // timestamps are collapsed after detection (keeping the last sample) so
    // downstream period extraction still sees a strictly increasing axis.
    for (size_t index = 1; index < data.size(); index++) {
        if (data[index - 1] > data[index]) {
            return false;
        }
    }

    return data.back() > data.front();
}

bool CircuitSimulationReader::can_be_voltage(std::vector<double> data, double limit) {
    if (data.size() == 0) {
        throw std::invalid_argument("vector data cannot be empty");
    }
    if (data.size() == 1) {
        return false;
    }

    std::vector<double> distinctValues;
    std::vector<size_t> distinctValuesCount;
    for (size_t index = 0; index < data.size(); index++) {
        bool isDistinct = true;
        for (size_t distincIndex = 0; distincIndex < distinctValues.size(); distincIndex++) {
            double distinctValue = distinctValues[distincIndex];
            double error = fabs(distinctValue - data[index]) / std::max(fabs(data[index]), fabs(distinctValue));
            if (std::isnan(error)) {
                error = fabs(distinctValue - data[index]);
            }
            if (error <= limit) {
                isDistinct = false;
                distinctValuesCount[distincIndex]++;
            }
        }
        if (isDistinct) {
            distinctValues.push_back(data[index]);
            distinctValuesCount.push_back(1);
        }
    }



    size_t significantDistinctValues = 0;
    for (size_t distincIndex = 0; distincIndex < distinctValuesCount.size(); distincIndex++) {
        if (distinctValuesCount[distincIndex] > data.size() * limit) {
            significantDistinctValues++;
        }
    }

    bool result = significantDistinctValues == 2 || significantDistinctValues == 3;
    return result;
}

bool CircuitSimulationReader::can_be_current(std::vector<double> data, double limit) {
    std::vector<double> diffValues;
    for (size_t index = 0; index < data.size(); index++) {
        double diff;
        if (index == 0) {
            diff = data[index] - data[data.size() - 1];
        }
        else {
            diff = data[index] - data[index - 1];
        }
        diffValues.push_back(diff);
    }

    return can_be_voltage(diffValues, limit);
}

char CircuitSimulationReader::guess_separator(std::string line){
    // Pick the candidate that produces the most columns (≥2), counting only
    // separator characters that appear *outside* double-quoted fields AND
    // outside balanced parentheses. This lets us correctly detect ';' as the
    // separator in
    //     "Voltage, primary";"Current, primary";"Time / s"
    // (commas live inside quotes) and ',' as the separator in an LTspice header
    //     time,V(N009,d),V(n016),I(L1)
    // where the comma inside the differential probe V(N009,d) must not be
    // counted — a naive std::count would over-count commas in both cases.
    static const std::vector<char> possibleSeparators = {',', ';', '\t', '|'};

    auto count_separators = [&](char sep) -> size_t {
        size_t count = 0;
        bool inQuotes = false;
        int parenDepth = 0;
        for (char c : line) {
            if (c == '"') {
                inQuotes = !inQuotes;
                continue;
            }
            if (!inQuotes) {
                if (c == '(') {
                    parenDepth++;
                }
                else if (c == ')' && parenDepth > 0) {
                    parenDepth--;
                }
            }
            if (!inQuotes && parenDepth == 0 && c == sep) {
                ++count;
            }
        }
        return count;
    };

    char bestSeparator = '\0';
    size_t bestColumns = 1;

    for (auto separator : possibleSeparators) {
        size_t numberColumns = count_separators(separator) + 1;
        if (numberColumns > bestColumns) {
            bestColumns = numberColumns;
            bestSeparator = separator;
        }
    }

    if (bestSeparator != '\0') {
        return bestSeparator;
    }

    // ABT #2374: PSIM and SIMetrix .txt exports separate their columns with runs of spaces. Only when
    // none of the separators above is in the header, so a name with a space in it ("I(L1) A") under a
    // comma or tab separator keeps that separator.
    if (split_fields(line, ' ').size() >= 2) {
        return ' ';
    }

    throw InvalidInputException(ErrorCode::INVALID_INPUT,
        "No column separator found (expected one of comma, semicolon, tab, pipe, or whitespace)");
}

Waveform CircuitSimulationReader::get_one_period(Waveform waveform, double frequency, bool sample, bool alignToZeroCrossing, const std::string& timeAxisName) {
    double period = 1.0 / frequency;
    if (!waveform.get_time()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing time data");
    }

    auto time = waveform.get_time().value();
    auto data = waveform.get_data();

    if (data.size() != time.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "CircuitSimulationReader::get_one_period: waveform has " +
            std::to_string(data.size()) + " samples but its time axis has " +
            std::to_string(time.size()) + " — the columns are misaligned");
    }

    double periodEnd = time.back();
    double periodStart = periodEnd - period;
    size_t periodStartIndex = 0;
    size_t periodStopIndex = -1;

    auto cachedWindow = _periodWindowPerTimeAxis.find(timeAxisName);
    if (cachedWindow != _periodWindowPerTimeAxis.end()) {
        periodStartIndex = cachedWindow->second.first;
        periodStopIndex = cachedWindow->second.second;
    }
    else {
        for (int i = time.size() - 1; i >= 0; --i)
        {
            if (time[i] <= periodStart) {
                periodStartIndex = i;
                break;
            }
        }

        // Only search for zero crossing if alignToZeroCrossing is true
        if (alignToZeroCrossing) {
            double previousData = data[periodStartIndex];
            for (int i = periodStartIndex - 1; i >= 0; --i)
            {
                if ((data[i] >= 0 && previousData <= 0) || (data[i] <= 0 && previousData >= 0)) {
                    periodStartIndex = i;
                    periodStart = time[i];
                    break;
                }
                previousData = data[i];
            }
        }


        // The window closes at the first sample at or past one period after its first sample.
        // A sample that misses the end only by the rounding of the exported time column counts
        // as on it: comparing exactly took the next sample too, a window of T plus one step
        // (ABT #1467).
        const double windowEnd = time[periodStartIndex] + period;
        const double endRoundingTolerance = 1e-6 * period;
        for (size_t i = periodStartIndex; i < time.size(); ++i)
        {
            if (time[i] >= windowEnd - endRoundingTolerance) {
                periodStopIndex = i + 1;
                break;
            }
        }
        // If the alignment back-walk pulled periodStart so far back that
        // periodStart + period > time.back(), the forward loop above never
        // assigns periodStopIndex (still SIZE_MAX from -1 init). Constructing
        // a vector with [begin+startIdx, begin+SIZE_MAX) trips length_error
        // deep in libstdc++. Surface a meaningful diagnostic at the source.
        if (periodStopIndex == static_cast<size_t>(-1)) {
            throw std::runtime_error(
                "CircuitSimulationReader::get_one_period: insufficient simulation "
                "data — could not find a complete period of " + std::to_string(period) +
                " s starting at t=" + std::to_string(periodStart) +
                " s (last sample at t=" + std::to_string(time.back()) +
                " s). Increase the converter's numSteadyStatePeriods or "
                "numPeriodsToExtract so the SPICE output covers at least one "
                "more switching period than the requested extraction window.");
        }
        _periodWindowPerTimeAxis[timeAxisName] = {periodStartIndex, periodStopIndex};
    }

    if (periodStopIndex > data.size() || periodStartIndex >= periodStopIndex) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "CircuitSimulationReader::get_one_period: extraction window [" +
            std::to_string(periodStartIndex) + ", " + std::to_string(periodStopIndex) +
            ") does not fit the waveform (" + std::to_string(data.size()) +
            " samples on time axis \"" + timeAxisName + "\")");
    }

    auto periodData = std::vector<double>(data.begin() + periodStartIndex, data.begin() + periodStopIndex);
    auto periodTime = std::vector<double>(time.begin() + periodStartIndex, time.begin() + periodStopIndex);


    double offset = periodTime[0];
    for (size_t index = 0; index < periodTime.size(); index++) {
        periodTime[index] -= offset;
    }
    // Exactly one period, [0, T]: the last sample is on T up to the column's rounding, or past it,
    // and then the waveform is cut at T between it and the previous sample (ABT #1467).
    if (periodTime.size() < 2) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "CircuitSimulationReader::get_one_period: the period window on time axis \"" + timeAxisName + "\" holds fewer than 2 samples");
    }
    {
        const size_t last = periodTime.size() - 1;
        if (std::fabs(periodTime[last] - period) > 1e-6 * period) {
            if (periodTime[last] < period || periodTime[last - 1] >= period) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT,
                    "CircuitSimulationReader::get_one_period: the period window on time axis \"" + timeAxisName + "\" does not bracket one period of " + std::to_string(period) + " s");
            }
            const double fraction = (period - periodTime[last - 1]) / (periodTime[last] - periodTime[last - 1]);
            periodData[last] = periodData[last - 1] + fraction * (periodData[last] - periodData[last - 1]);
        }
        periodTime[last] = period;
    }



    Waveform newWaveform;
    newWaveform.set_data(periodData);
    newWaveform.set_time(periodTime);

    if (sample) {
        // One period of an export can hold hundreds of thousands of points; keep at most the
        // imported-waveform maximum per period (ABT #1325).
        auto sampledWaveform = Inputs::calculate_sampled_waveform(newWaveform, frequency, std::nullopt,
            Settings::GetInstance().get_inputs_maximum_number_points_sampled_imported_waveforms());
        return sampledWaveform;
    }
    else {
        return newWaveform;
    }
}

CircuitSimulationReader::CircuitSimulationSignal CircuitSimulationReader::find_time(std::vector<CircuitSimulationReader::CircuitSimulationSignal> columns) {
    for (auto column : columns) {
        if (is_time_axis(column)) {
            column.type = DataType::TIME;
            return column;
        }
    }
    std::string message = "no time column found";
    size_t dataRows = 0;
    for (const auto& column : columns) {
        dataRows = std::max(dataRows, column.data.size());
    }
    if (dataRows < 2) {
        // A time axis needs at least two rows (ABT #2374): with fewer, no cell is to blame.
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            message + ": the file has fewer than 2 data rows (" + std::to_string(dataRows) + ")");
    }
    for (const auto& column : columns) {
        if (!column.unreadableCells.empty()) {
            // A time axis needs a number on every row (ABT #2374): name the first cell that is not one.
            message += " (a time column needs a number on every row; " +
                       unreadable_cell_message(column.unreadableCells.front(), column.name) + ")";
            break;
        }
    }
    throw InvalidInputException(ErrorCode::MISSING_DATA, message);
}

Waveform CircuitSimulationReader::extract_waveform(CircuitSimulationReader::CircuitSimulationSignal signal, double frequency, bool sample) {
    return extract_waveform(signal, _time, frequency, sample);
}

Waveform CircuitSimulationReader::extract_waveform(CircuitSimulationReader::CircuitSimulationSignal signal, const CircuitSimulationReader::CircuitSimulationSignal& timeSignal, double frequency, bool sample) {
    if (signal.data.size() != timeSignal.data.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Column \"" + signal.name + "\" has " + std::to_string(signal.data.size()) +
            " samples but its time column \"" + timeSignal.name + "\" has " +
            std::to_string(timeSignal.data.size()) +
            ". The columns belong to different acquisitions or the file has missing "
            "cells — pick the time column that was exported together with this signal.");
    }

    // The time axis decides which rows form the period, so all of it is read (ABT #2374).
    if (!timeSignal.unreadableCells.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Column \"" + timeSignal.name + "\" cannot be the time axis of \"" + signal.name + "\": " +
            unreadable_cell_message(timeSignal.unreadableCells.front(), timeSignal.name));
    }

    // Collapse repeated consecutive timestamps, keeping the LAST sample at each
    // timestamp. Exports that round the time column to a few significant
    // figures emit several rows sharing one timestamp; without this the axis
    // is not strictly increasing and the sampled-waveform interpolation
    // divides by zero. Done per (time, signal) pair: in multi-acquisition
    // files each time column has its own duplicate pattern.
    std::vector<double> time;
    std::vector<double> data;
    time.reserve(timeSignal.data.size());
    data.reserve(signal.data.size());
    // The signal's unreadable cells that survive the collapse, with their position in `data`.
    std::vector<std::pair<size_t, const UnreadableCell*>> keptUnreadableCells;
    size_t nextUnreadableCell = 0;
    for (size_t index = 0; index < timeSignal.data.size(); ++index) {
        const bool isUnreadable = nextUnreadableCell < signal.unreadableCells.size() &&
                                  signal.unreadableCells[nextUnreadableCell].index == index;
        if (index + 1 == timeSignal.data.size() || timeSignal.data[index] != timeSignal.data[index + 1]) {
            if (isUnreadable) {
                keptUnreadableCells.emplace_back(data.size(), &signal.unreadableCells[nextUnreadableCell]);
            }
            time.push_back(timeSignal.data[index]);
            data.push_back(signal.data[index]);
        }
        if (isUnreadable) {
            ++nextUnreadableCell;
        }
    }

    Waveform waveform;
    waveform.set_data(data);
    waveform.set_time(time);

    if (!keptUnreadableCells.empty()) {
        // ABT #2374: a cell that is not a number may sit outside the period read from this column (a NaN
        // on a simulator's first sample), but never inside it. The period window is located first,
        // without sampling, and checked; only then is the waveform extracted from that same window.
        const bool windowWasCached = _periodWindowPerTimeAxis.count(timeSignal.name) > 0;
        get_one_period(waveform, frequency, false, true, timeSignal.name);
        const auto [periodStartIndex, periodStopIndex] = _periodWindowPerTimeAxis.at(timeSignal.name);
        for (const auto& [position, cell] : keptUnreadableCells) {
            if (position >= periodStartIndex && position < periodStopIndex) {
                if (!windowWasCached) {
                    // The window was located on a column whose period cannot be read: do not keep it.
                    _periodWindowPerTimeAxis.erase(timeSignal.name);
                }
                throw InvalidInputException(ErrorCode::INVALID_INPUT,
                    unreadable_cell_message(*cell, signal.name) + ", inside the period read from column \"" +
                    signal.name + "\" (time column \"" + timeSignal.name + "\")");
            }
        }
    }
    return get_one_period(waveform, frequency, sample, true, timeSignal.name);
}

std::vector<int> get_numbers_in_string(std::string s) {
    std::regex regex(R"(\d+)");   // matches a sequence of digits
    std::vector<int> numbers;
    std::smatch match;
    while (std::regex_search(s, match, regex)) {
        numbers.push_back(std::stoi(match.str()));
        s = match.suffix();
    }

    return numbers;
}

bool CircuitSimulationReader::extract_winding_indexes(size_t numberWindings) {
    size_t numberFoundIndexes = 0;
    std::vector<size_t> indexes;
    // Insertion order matters: longer / more-specific labels must be checked
    // before short single-letter fallbacks, otherwise "I_trafo_HV" would match
    // "a" (from "trafo") before "HV". Using std::map iterated alphabetically,
    // which is what the previous code did by accident.
    const std::vector<std::pair<std::string, size_t>> windingLabels = {
        {"pri", 0},
        {"sec", 1},
        {"aux", 2},
        {"ter", 2},
        {"HV", 0},
        {"LV", 1},
        {"a", 0},
        {"b", 1},
        {"c", 2},
    };

    std::vector<CircuitSimulationSignal> columnsWithIndexes;
    std::vector<CircuitSimulationSignal> columnsWithResetIndexes;

    for (auto column : _columns) {
        column.windingIndex = -1;
        if (!is_time_axis(column)) {
            auto numbersInColumnName = get_numbers_in_string(column.name);
            if (numberWindings == 1) {
                // One winding: every signal in the file is that winding's. The digits in a SPICE
                // probe name belong to a node or a component (I(L1), V(p1,p2)), not to a winding;
                // ranking them as windings put V(p1,p2) on a second winding this magnetic does not
                // have, and the voltage was silently left out of the import.
                numberFoundIndexes++;
                indexes.push_back(0);
                column.windingIndex = 0;
            }
            else if (numbersInColumnName.size() > 0) {
                numberFoundIndexes++;
                indexes.push_back(numbersInColumnName.back());
                column.windingIndex = numbersInColumnName.back();
            }
            else {
                bool found = false;
                for (auto [label, windingIndex] : windingLabels) {
                    if (column.name.find(label) != std::string::npos)  {
                        numberFoundIndexes++;
                        indexes.push_back(windingIndex);
                        column.windingIndex = windingIndex;
                        found = true;
                        break;
                    }
                }
                if (!found) {
                    column.windingIndex = 0;
                    indexes.push_back(0);
                }
            }
        }
        columnsWithIndexes.push_back(column);
    }

    std::sort(indexes.begin(),indexes.end());
    indexes.resize(distance(indexes.begin(),std::unique(indexes.begin(),indexes.end())));

    for (size_t index = 0; index < indexes.size(); index++) {
        for (auto column : columnsWithIndexes) {
            if (column.windingIndex == indexes[index]) {
                column.windingIndex = index;
                columnsWithResetIndexes.push_back(column);
            }
        }
    }

    _columns = columnsWithResetIndexes;
    return numberFoundIndexes >= numberWindings;
}

std::vector<double> rolling_window_filter(std::vector<double> data) {

    size_t rollingFactorDividend = 192;
    size_t rollingFactor = data.size() / rollingFactorDividend;

    if (rollingFactor < 1){
        rollingFactor = 1;
    }

    for (size_t i = 0; i < rollingFactor - 1; ++i) {
        data.push_back(data[i]);
    }
    std::vector<double> ones(rollingFactor, 1.0);

    auto cleanData = convolution_valid(data, ones);
    for (size_t i = 0; i < cleanData.size(); ++i) {
        cleanData[i] /= rollingFactor;
    }
    return cleanData;
}

// Helper: check if a character is a word boundary (non-alphanumeric or start/end of string)
static bool is_word_boundary(const std::string& str, size_t pos) {
    if (pos == 0 || pos >= str.size()) return true;
    char c = str[pos - 1];
    return !std::isalnum(static_cast<unsigned char>(c)) && c != '_';
}

// Helper: check if alias matches at a word boundary in the name
static bool matches_at_word_boundary(const std::string& name, const std::string& prefix) {
    size_t pos = 0;
    while ((pos = name.find(prefix, pos)) != std::string::npos) {
        // Check that the match is at a word boundary (preceded by non-alnum or start of string)
        if (is_word_boundary(name, pos)) {
            // For single-char prefixes, also check that the next char (if any) is uppercase or non-alpha
            // This ensures "I" matches "Ipri" but not the "I" in "Inductor"
            size_t endPos = pos + prefix.size();
            if (endPos >= name.size()) return true;
            char nextChar = name[endPos];
            // If prefix is a single uppercase letter, the next char should not be lowercase
            // (to avoid matching "I" in "Inductor" or "V" in "Voltage")
            if (prefix.size() == 1 && std::isupper(static_cast<unsigned char>(prefix[0]))) {
                if (std::islower(static_cast<unsigned char>(nextChar))) {
                    pos++;
                    continue;
                }
            }
            return true;
        }
        pos++;
    }
    return false;
}

std::optional<CircuitSimulationReader::DataType> CircuitSimulationReader::guess_type_by_name(std::string name) {
    // 1. Check time aliases first (substring match is fine for multi-char aliases)
    for (const auto& timeAlias : _timeAliases) {
        if (name.find(timeAlias) != std::string::npos)  {
            return CircuitSimulationReader::DataType::TIME;
        }
    }

    // 2. Check magnetizing current BEFORE regular current (more specific first)
    for (const auto& magAlias : _magnetizingCurrentAliases) {
        if (name.find(magAlias) != std::string::npos)  {
            return CircuitSimulationReader::DataType::MAGNETIZING_CURRENT;
        }
    }

    // 3. Check multi-char current aliases (substring match)
    for (const auto& currentAlias : _currentAliases) {
        if (name.find(currentAlias) != std::string::npos)  {
            return CircuitSimulationReader::DataType::CURRENT;
        }
    }

    // 4. Check multi-char voltage aliases (substring match)
    for (const auto& voltageAlias : _voltageAliases) {
        if (name.find(voltageAlias) != std::string::npos)  {
            return CircuitSimulationReader::DataType::VOLTAGE;
        }
    }

    // 5. Check single-char prefixes with word-boundary awareness
    for (const auto& prefix : _currentPrefixes) {
        if (matches_at_word_boundary(name, prefix)) {
            return CircuitSimulationReader::DataType::CURRENT;
        }
    }

    for (const auto& prefix : _voltagePrefixes) {
        if (matches_at_word_boundary(name, prefix)) {
            return CircuitSimulationReader::DataType::VOLTAGE;
        }
    }

    return std::nullopt;
}

bool CircuitSimulationReader::extract_column_types(double frequency) {
    bool result = true;
    std::vector<std::map<std::string, std::string>> columnNameToSignalPerWinding;
    std::vector<CircuitSimulationSignal> columnsWithTypes;

    for (auto column : _columns) {
        if (is_time_axis(column)) {
            column.type = DataType::TIME;
        }
        else if (!column.unreadableCells.empty()) {
            // ABT #2374: a column with cells that are not numbers is not read to guess its type (that
            // would refuse the file for a column the user may never map). Only its name can say what it
            // is; mapped, its period is still checked when it is extracted.
            auto guessedType = guess_type_by_name(column.name);
            column.type = guessedType ? guessedType.value() : DataType::UNKNOWN;
            columnsWithTypes.push_back(column);
        }
        else {

            auto waveform = extract_waveform(column, frequency, false);
            auto data = waveform.get_data();
            int timeout = 100;

            auto guessedType = guess_type_by_name(column.name);

            if (guessedType) {
                column.type = guessedType.value();
            }
            else {
                while (timeout > 0) {
                    if (can_be_current(data)) {
                        column.type = DataType::CURRENT;
                        break;
                    }
                    else if (can_be_voltage(data)) {
                        column.type = DataType::VOLTAGE;
                        break;
                    }
                    else {
                        data = rolling_window_filter(data);
                    }
                    timeout--;
                } 
                if (timeout == 0) {
                    column.type = DataType::UNKNOWN;
                    // throw std::runtime_error("Unknown type");
                }
            }
            columnsWithTypes.push_back(column);
        }
    }
    _columns = columnsWithTypes;
    return result;
}

std::vector<std::map<std::string, std::string>> CircuitSimulationReader::extract_map_column_names(size_t numberWindings, double frequency) {
    OperatingPoint operatingPoint;
    std::vector<std::map<std::string, std::string>> columnNameToSignalPerWinding;

    std::vector<OperatingPointExcitation> excitationsPerWinding;

    extract_winding_indexes(numberWindings);
    extract_column_types(frequency);
    for (size_t windingIndex = 0; windingIndex < numberWindings; windingIndex++) {
        std::map<std::string, std::string> columnNameToSignal;
        columnNameToSignal["time"] = _time.name;
        columnNameToSignal["current"] = "";
        columnNameToSignal["voltage"] = "";
        for (auto column : _columns) {
            if (column.windingIndex == windingIndex && column.type == DataType::CURRENT) {
                columnNameToSignal["current"] = column.name;
            }
            if (column.windingIndex == windingIndex && column.type == DataType::MAGNETIZING_CURRENT) {
                columnNameToSignal["magnetizingCurrent"] = column.name;
            }
            if (column.windingIndex == windingIndex && column.type == DataType::VOLTAGE) {
                columnNameToSignal["voltage"] = column.name;
            }
        }

        columnNameToSignalPerWinding.push_back(columnNameToSignal);
    }

    return columnNameToSignalPerWinding;
}

bool CircuitSimulationReader::assign_column_names(std::vector<std::map<std::string, std::string>> columnNames) {
    std::vector<CircuitSimulationSignal> assignedColumns;
    for (size_t windingIndex = 0; windingIndex < columnNames.size(); windingIndex++) {
        for (auto [columnType, columnName] : columnNames[windingIndex]) {

            for (auto column : _columns) {
                if (column.name == columnName && columnType == "current") {
                    column.type = DataType::CURRENT;
                    column.windingIndex = windingIndex;
                    assignedColumns.push_back(column);
                }
                if (column.name == columnName && columnType == "magnetizingCurrent") {
                    column.type = DataType::MAGNETIZING_CURRENT;
                    column.windingIndex = windingIndex;
                    assignedColumns.push_back(column);
                }
                if (column.name == columnName && columnType == "voltage") {
                    column.type = DataType::VOLTAGE;
                    column.windingIndex = windingIndex;
                    assignedColumns.push_back(column);
                }
                if (column.name == columnName && columnType == "time") {
                    column.type = DataType::TIME;
                    column.windingIndex = windingIndex;
                    assignedColumns.push_back(column);
                }
            }
        }
    }

    _columns = assignedColumns;

    return true;
}

OperatingPoint CircuitSimulationReader::extract_operating_point(size_t numberWindings, double frequency, std::optional<std::vector<std::map<std::string, std::string>>> mapColumnNames, double ambientTemperature) {
    OperatingPoint operatingPoint;

    std::vector<OperatingPointExcitation> excitationsPerWinding;
    std::map<size_t, CircuitSimulationSignal> timeColumnPerWinding;
    if (!mapColumnNames) {
        extract_winding_indexes(numberWindings);
        extract_column_types(frequency);
    }
    else {
        assign_column_names(mapColumnNames.value());
        // Honor the time column the user selected for each winding. Signals
        // were previously always paired with the file's FIRST time-like
        // column, so in a file carrying several acquisitions side by side
        // (Time/s_1, Time/s_2, …) every acquisition after the first was
        // plotted against the wrong axis.
        for (auto& column : _columns) {
            if (column.type == DataType::TIME) {
                timeColumnPerWinding[column.windingIndex] = column;
            }
        }
    }
    auto timeForWinding = [&](size_t windingIndex) -> const CircuitSimulationSignal& {
        auto found = timeColumnPerWinding.find(windingIndex);
        return found != timeColumnPerWinding.end()? found->second : _time;
    };

    for (size_t windingIndex = 0; windingIndex < numberWindings; windingIndex++) {
        OperatingPointExcitation excitation;
        for (auto column : _columns) {
            excitation.set_frequency(frequency);
            if (column.windingIndex == windingIndex && column.type == DataType::CURRENT) {
                auto waveform = extract_waveform(column, timeForWinding(windingIndex), frequency);
                SignalDescriptor current;
                current.set_waveform(waveform);
                // Calculate processed data for current
                auto currentProcessed = Inputs::calculate_processed_data(waveform, frequency, true);
                current.set_processed(currentProcessed);
                // Harmonics: downstream consumers (Inputs::prune_harmonics, core/copper
                // loss models) require .harmonics() to be set on every SignalDescriptor
                // returned from a simulation. Skipping this caused bad_optional_access
                // in DAB / resonant simulated operating-point flows.
                current.set_harmonics(Inputs::calculate_harmonics_data(waveform, frequency));
                excitation.set_current(current);
            }
            if (column.windingIndex == windingIndex && column.type == DataType::MAGNETIZING_CURRENT) {
                auto waveform = extract_waveform(column, timeForWinding(windingIndex), frequency);
                SignalDescriptor current;
                current.set_waveform(waveform);
                // Calculate processed data for magnetizing current
                auto currentProcessed = Inputs::calculate_processed_data(waveform, frequency, true);
                current.set_processed(currentProcessed);
                current.set_harmonics(Inputs::calculate_harmonics_data(waveform, frequency));
                excitation.set_magnetizing_current(current);
            }
            if (column.windingIndex == windingIndex && column.type == DataType::VOLTAGE) {
                auto waveform = extract_waveform(column, timeForWinding(windingIndex), frequency);
                SignalDescriptor voltage;
                voltage.set_waveform(waveform);
                // Calculate processed data for voltage
                auto voltageProcessed = Inputs::calculate_processed_data(waveform, frequency, true);
                voltage.set_processed(voltageProcessed);
                voltage.set_harmonics(Inputs::calculate_harmonics_data(waveform, frequency));
                excitation.set_voltage(voltage);
            }
        }
        excitationsPerWinding.push_back(excitation);
    }

    // Remove trailing empty excitations (no current, no voltage, no magnetizing current)
    // This handles the case where the user requests more windings than the data supports
    while (excitationsPerWinding.size() > 1) {
        auto& last = excitationsPerWinding.back();
        if (!last.get_current() && !last.get_voltage() && !last.get_magnetizing_current()) {
            excitationsPerWinding.pop_back();
        }
        else {
            break;
        }
    }

    operatingPoint.set_excitations_per_winding(excitationsPerWinding);
    OperatingConditions conditions;
    conditions.set_cooling(std::nullopt);    
    conditions.set_ambient_temperature(ambientTemperature);
    operatingPoint.set_conditions(conditions);

    return operatingPoint;
}




// The curve-fitting modes that exist: ANALYTICAL 0, LADDER 1, ROSANO 3, ROSANO_RLC 4. 2 was FRACPOLE, removed with ABT #2522
// (Alf, 2026-11-27); the remaining values were NOT renumbered, so a stored 2 (or any other int) throws instead of becoming
// another mode.
void CircuitSimulatorExporter::throw_unsupported_curve_fitting_mode(int mode, const std::string& where) {
    throw InvalidInputException(ErrorCode::UNSUPPORTED_CURVE_FITTING_MODE,
        where + ": curve-fitting mode " + std::to_string(mode) + " does not exist (" +
        (mode == 2 ? std::string("2 was FRACPOLE, removed") : std::string("not one of")) +
        "; the modes are ANALYTICAL 0, LADDER 1, ROSANO 3, ROSANO_RLC 4, and AUTO 5 to read the setting)");
}

CircuitSimulatorExporterCurveFittingModes CircuitSimulatorExporter::resolve_curve_fitting_mode(
    CircuitSimulatorExporterCurveFittingModes mode) {
    int value = static_cast<int>(mode);
    if (mode == CircuitSimulatorExporterCurveFittingModes::AUTO) {
        auto& settings = OpenMagnetics::Settings::GetInstance();
        value = settings.get_circuit_simulator_curve_fitting_mode();
        mode = static_cast<CircuitSimulatorExporterCurveFittingModes>(value);
        if (mode == CircuitSimulatorExporterCurveFittingModes::AUTO) {
            throw_unsupported_curve_fitting_mode(value, "Settings circuitSimulatorCurveFittingMode (AUTO cannot resolve to itself)");
        }
    }
    switch (mode) {
        case CircuitSimulatorExporterCurveFittingModes::ANALYTICAL:
        case CircuitSimulatorExporterCurveFittingModes::LADDER:
        case CircuitSimulatorExporterCurveFittingModes::ROSANO:
        case CircuitSimulatorExporterCurveFittingModes::ROSANO_RLC:
            return mode;
        case CircuitSimulatorExporterCurveFittingModes::AUTO:
            break;
    }
    throw_unsupported_curve_fitting_mode(value, "resolve_curve_fitting_mode");
}




// ABT #2522: the saturating magnetizing inductance of the circuit exports reads MKF's own DC-bias model.
FluxLinkageCurve CircuitSimulatorExporter::calculate_flux_linkage_curve(Magnetic magnetic, double temperature, size_t numberPoints) {
    if (numberPoints < 3) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "A flux-linkage table needs at least 3 points, got " + std::to_string(numberPoints));
    }
    // Scale of the table: MKF's saturation current (B_sat*N*A_e/L). It only sets where the search for the
    // knee starts; the table itself is MKF's DC-bias sweep, extended until that sweep reports the core
    // saturated (ResultsAnalyzer::check_saturation, the same flag sweep_magnetizing_inductance_over_dc_bias
    // draws). Past the knee the model takes the air-core permeability (mu_r = 1, ABT #1855), so the table's
    // last segment is the air-core inductance and ngspice's linear extrapolation of pwl() beyond the table
    // continues it exactly.
    Magnetic mutableMagnetic = magnetic;
    double saturationCurrent = mutableMagnetic.calculate_saturation_current(temperature, true);
    if (!(saturationCurrent > 0) || !std::isfinite(saturationCurrent)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
            "Saturating inductor export: the saturation current of " + magnetic.get_reference() + " is " +
            std::to_string(saturationCurrent) + " A, no flux-linkage table can be scaled from it");
    }
    // The table is built in octaves: 0..2 Isat, then 2..4 Isat, 4..8 Isat, ... with numberPoints each, until
    // the sweep reports the core saturated. Each octave keeps its own resolution, so the roll-off below Isat,
    // where the inductance changes fastest, is not thinned out when the knee lies far above Isat (powder cores
    // reach it at several times B_sat*N*A_e/L).
    const size_t maximumOctaves = 9;
    FluxLinkageCurve result;
    std::vector<bool> saturated;
    double currentStart = 0;
    double currentStop = 2 * saturationCurrent;
    for (size_t octave = 0; octave < maximumOctaves; ++octave, currentStart = currentStop, currentStop *= 2) {
        auto curve = Sweeper::sweep_magnetizing_inductance_over_dc_bias(magnetic, currentStart, currentStop, numberPoints, temperature);
        const auto& currents = curve.get_x_points();
        const auto& inductances = curve.get_y_points();
        if (!curve.get_saturated_points() || curve.get_saturated_points()->size() != currents.size() || currents.size() != numberPoints) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                "Saturating inductor export: the DC-bias sweep from " + std::to_string(currentStart) + " A to " +
                std::to_string(currentStop) + " A did not return " + std::to_string(numberPoints) + " points with saturation flags");
        }
        const auto& saturatedPoints = curve.get_saturated_points().value();
        // Each octave after the first starts at the previous octave's last current: skip the repeated point.
        for (size_t i = (octave == 0 ? 0 : 1); i < currents.size(); ++i) {
            if (!(inductances[i] > 0) || !std::isfinite(inductances[i])) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
                    "Saturating inductor export: MKF's DC-bias inductance at " + std::to_string(currents[i]) +
                    " A is " + std::to_string(inductances[i]) + " H; a flux-linkage table needs it positive");
            }
            double fluxLinkage = 0;
            if (!result.currents.empty()) {
                // lambda(I) = integral_0^I L_inc(i) di; the DC-bias inductance is the incremental (small-signal
                // at bias) one, as the materials' permeability-against-bias data are.
                fluxLinkage = result.fluxLinkages.back() + 0.5 * (inductances[i] + result.inductances.back()) * (currents[i] - result.currents.back());
            }
            result.currents.push_back(currents[i]);
            result.inductances.push_back(inductances[i]);
            result.fluxLinkages.push_back(fluxLinkage);
            saturated.push_back(saturatedPoints[i]);
        }
        auto knee = std::find(saturated.begin(), saturated.end(), true);
        // The last two segments must lie wholly past the knee, so that the extrapolation beyond the table is
        // the air-core inductance and not a rolled-off one.
        if (knee != saturated.end() && static_cast<size_t>(knee - saturated.begin()) + 2 < saturated.size()) {
            result.kneeCurrent = result.currents[static_cast<size_t>(knee - saturated.begin())];
            return result;
        }
    }
    throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT,
        "Saturating inductor export: MKF's DC-bias model of " + magnetic.get_reference() +
        " does not reach saturation up to " + std::to_string(currentStart) + " A (" +
        std::to_string(currentStart / saturationCurrent) + "x its saturation current " +
        std::to_string(saturationCurrent) + " A); the table cannot reach the air-core region");
}


GseCoreLossParams CircuitSimulatorExporter::calculate_gse_core_loss_params(
    Magnetic magnetic, double frequency, double temperature, GseCoreLossPart part, std::optional<CoreLossReferenceFlux> reference) {

    GseCoreLossParams p;
    p.part = part;
    p.frequency = frequency;
    p.reference = reference;

    auto core = magnetic.get_core();
    auto material = CoreLossesModel::resolve_loss_material(core);

    // ABT #2522: the large-signal loss of the requested part, as MKF's loss model gives it under a sinusoidal flux of
    // peak B at f. The vendor formulas first (as the linear network's plan), then the Steinmetz ranges (the range at
    // the export frequency, held while the local power law is taken; get_steinmetz_coefficients throws outside the
    // fitted span). A loss factor or a complex permeability is small-signal data and gives no element.
    std::optional<std::function<double(double, double)>> loss;
    auto proprietaryPart = [&](bool hysteresis) {
        return [&material, hysteresis](double f, double b) {
            auto parts = CoreLossesProprietaryModel::get_volumetric_losses_parts(material, f, b, b);
            if (hysteresis) {
                return parts.hysteresis.value();
            }
            return parts.total;
        };
    };
    std::optional<SteinmetzCoreLossesMethodRangeDatum> steinmetzDatum;
    if (part == GseCoreLossPart::HYSTERESIS) {
        for (auto method : {VolumetricCoreLossesMethodType::MICROMETALS, VolumetricCoreLossesMethodType::POCO}) {
            if (default_method_data(material, method)) {
                p.method = method;
                loss = proprietaryPart(true);
                break;
            }
        }
    }
    else {
        for (auto method : {VolumetricCoreLossesMethodType::MICROMETALS, VolumetricCoreLossesMethodType::POCO,
                            VolumetricCoreLossesMethodType::MAGNETICS, VolumetricCoreLossesMethodType::TDG}) {
            if (default_method_data(material, method)) {
                p.method = method;
                loss = proprietaryPart(false);
                break;
            }
        }
        if (!loss && default_method_data(material, VolumetricCoreLossesMethodType::STEINMETZ)) {
            p.method = VolumetricCoreLossesMethodType::STEINMETZ;
            steinmetzDatum = CoreLossesModel::get_steinmetz_coefficients(material, frequency);
            loss = [&steinmetzDatum, temperature](double f, double b) {
                return CoreLossesSteinmetzModel::get_volumetric_losses(steinmetzDatum.value(), f, b, b, temperature);
            };
        }
    }
    if (!loss) {
        p.status = GseCoreLossStatus::NO_LARGE_SIGNAL_DATA;
        return p;
    }
    // The flux the local power law is taken at (Alf, 2026-11-26): the reference's (the design's flux) when given.
    // Without one, only a loss that is an exact power law in B has a flux-independent element (its log-slope in B is
    // its exponent at every B; it is read at 1 T): Steinmetz, Magnetics, TDG, and the POCO hysteresis term
    // a (10 B)^b f. The Micrometals forms and the whole POCO formula are not, and throw.
    bool exactPowerLawInFlux = p.method == VolumetricCoreLossesMethodType::STEINMETZ || p.method == VolumetricCoreLossesMethodType::MAGNETICS ||
                               p.method == VolumetricCoreLossesMethodType::TDG ||
                               (p.method == VolumetricCoreLossesMethodType::POCO && part == GseCoreLossPart::HYSTERESIS);
    double fluxDensity = (reference || !exactPowerLawInFlux)
        ? required_reference_flux_density(material, reference, "behavioural core-loss element (" + std::string(magic_enum::enum_name(p.method)) + " " +
                                          std::string(magic_enum::enum_name(part)) + ", not a power law in B)")
        : exactSquareLawEvaluationFluxDensity;
    p.referenceFluxDensity = fluxDensity;

    // The local power law k f^alpha B^beta of that loss at (f, B_ref): exactly the material's coefficients for a
    // Steinmetz or Magnetics law (the logarithmic derivatives of a power law are its exponents), the tangent of the
    // Micrometals and POCO forms there.
    const double step = 0.01;
    auto logSlope = [&](bool inFrequency) {
        double up = inFrequency ? loss.value()(frequency * (1 + step), fluxDensity) : loss.value()(frequency, fluxDensity * (1 + step));
        double down = inFrequency ? loss.value()(frequency * (1 - step), fluxDensity) : loss.value()(frequency, fluxDensity * (1 - step));
        return std::log(up / down) / std::log((1 + step) / (1 - step));
    };
    double alpha = logSlope(true);
    double beta = logSlope(false);
    double atPoint = loss.value()(frequency, fluxDensity);
    double k = atPoint / (std::pow(frequency, alpha) * std::pow(fluxDensity, beta));
    if (!(std::isfinite(alpha) && std::isfinite(beta) && std::isfinite(k) && alpha > 0 && beta > 0 && k > 0)) {
        p.status = GseCoreLossStatus::NOT_A_POWER_LAW;
        p.alpha = alpha;
        p.beta = beta;
        p.k = k;
        return p;
    }
    if (beta < alpha) {
        p.status = GseCoreLossStatus::BETA_BELOW_ALPHA;  // |B|^(beta-alpha) would be singular at B = 0
        p.alpha = alpha;
        p.beta = beta;
        p.k = k;
        return p;
    }

    // GSE coefficient k1: calibrated so that for a sinusoidal B the cycle-average of
    // p(t) = k1*|dB/dt|^alpha*|B|^(beta-alpha) equals the Steinmetz loss k*f^alpha*B_peak^beta.
    //   k1 = k / [ (2*pi)^(alpha-1) * integral_0^{2*pi} |cos t|^alpha * |sin t|^(beta-alpha) dt ]
    // (identical construction to CoreLossesIGSEModel::get_ki, but with |sin t|^(beta-alpha) in the
    // integrand instead of the constant 2^(beta-alpha): GSE uses the instantaneous |B|, iGSE the
    // per-cycle peak-to-peak swing.)
    size_t nPoints = settings.get_inputs_number_points_sampled_waveforms();
    if (nPoints < 8) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Behavioural core loss: Settings inputsNumberPointsSampledWaveforms is " +
                                    std::to_string(nPoints) + "; the GSE integral needs at least 8");
    }
    double integral = 0.0;
    for (size_t i = 0; i < nPoints; ++i) {
        double theta = static_cast<double>(i) * 2.0 * std::numbers::pi / static_cast<double>(nPoints);
        integral += std::pow(std::fabs(std::cos(theta)), alpha) *
                    std::pow(std::fabs(std::sin(theta)), beta - alpha) *
                    2.0 * std::numbers::pi / static_cast<double>(nPoints);
    }
    double k1 = k / (std::pow(2.0 * std::numbers::pi, alpha - 1.0) * integral);

    // Core geometry: effective volume + effective area, and the main-winding turns.
    auto processedDescription = core.get_processed_description();
    if (!processedDescription) {
        throw CoreNotProcessedException("behavioural core-loss element of " + magnetic.get_reference());
    }
    auto effectiveParameters = processedDescription.value().get_effective_parameters();
    double A_e = effectiveParameters.get_effective_area();
    double V_e = effectiveParameters.get_effective_volume();
    auto coil = magnetic.get_coil();
    if (coil.get_functional_description().empty()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Behavioural core loss of " + magnetic.get_reference() + ": the coil has no windings");
    }
    double N = static_cast<double>(coil.get_functional_description()[0].get_number_turns());
    if (!(A_e > 0 && V_e > 0 && N > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Behavioural core loss of " + magnetic.get_reference() + ": A_e " + std::to_string(A_e) +
                                    " m2, V_e " + std::to_string(V_e) + " m3, N " + std::to_string(N) + "; all must be positive");
    }

    // I_loss = P/V_L with P = V_e*k1*|dB/dt|^alpha*|B|^(beta-alpha), dB/dt = V_L/(N*A_e),
    // B = lambda/(N*A_e):  I_loss = [V_e*k1/(N*A_e)^beta] * sgn(V_L)*|V_L|^(alpha-1)*|lambda|^(beta-alpha).
    p.gc = V_e * k1 / std::pow(N * A_e, beta);
    p.k = k;
    p.alpha = alpha;
    p.beta = beta;
    p.nTurns = N;
    p.effectiveArea = A_e;
    // The smoothing voltage V0 of sign(V) (GseCoreLossParams::smoothingVoltage, Alf 2026-11-26): from the design's own
    // dB/dt, the peak winding voltage of a sinusoidal flux of the reference amplitude at the reference frequency (the
    // operating point's switching frequency; a caller's flux is taken at the export frequency).
    if (reference) {
        double referenceFrequency = frequency;
        if (reference->frequency) {
            referenceFrequency = reference->frequency.value();
        }
        double peakVoltage = N * A_e * 2.0 * std::numbers::pi * referenceFrequency * reference->magneticFluxDensityAcPeak;
        if (!(std::isfinite(peakVoltage) && peakVoltage > 0)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Behavioural core loss of " + magnetic.get_reference() +
                                       ": the reference peak winding voltage is " + std::to_string(peakVoltage) + " V");
        }
        p.referencePeakVoltage = peakVoltage;
        p.smoothingVoltage = GseCoreLossParams::smoothingFraction * peakVoltage;
    }
    if (!(std::isfinite(p.gc) && p.gc > 0)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Behavioural core loss of " + magnetic.get_reference() + ": gc = " + std::to_string(p.gc));
    }
    p.status = GseCoreLossStatus::VALID;
    return p;
}

CoreLossModel CircuitSimulatorExporter::calculate_core_loss_model(Magnetic magnetic, double frequency, double temperature, CoreLossTopology topology,
                                                                  std::optional<CoreLossReferenceFlux> reference, bool behaviouralSupported) {
    // ABT #2522 (Alf's design of 2026-11-25): one core-loss model for all five exporters.
    CoreLossModel model;
    // An emitted behavioural element needs its smoothing voltage V0, which needs the design's flux (GseCoreLossParams).
    auto require_smoothing_voltage = [&](const GseCoreLossParams& params) {
        if (params.is_valid() && !params.smoothingVoltage) {
            throw MissingCoreLossReferenceFluxException(magnetic.get_core().resolve_material().get_name(),
                                                        "behavioural core-loss element (its sign(V) smoothing voltage V0 is 1 % of the design's peak winding voltage)");
        }
    };
    if (!behaviouralSupported) {
        // The simulator format has no behavioural element: the network is the netlist's whole core loss.
        model.network = calculate_core_shunt_network(magnetic, temperature, topology, reference);
        check_core_shunt_network(magnetic, temperature, model.network);
        model.emitNetwork = model.network.plan.status == CoreLossNetworkStatus::FITTED || model.network.plan.status == CoreLossNetworkStatus::FITTED_ONE_FREQUENCY;
        model.behaviouralStatus = BehaviouralCoreLossStatus::UNSUPPORTED_BY_SIMULATOR;
        return model;
    }
    if (settings.get_circuit_simulator_include_steinmetz_core_loss()) {
        // Asked for: the behavioural element carries the whole loss, and the linear network is left out (it would
        // count the loss twice). Without a large-signal form the network stays.
        model.behavioural = calculate_gse_core_loss_params(magnetic, frequency, temperature, GseCoreLossPart::FULL, reference);
        require_smoothing_voltage(model.behavioural);
        if (model.behavioural.is_valid()) {
            model.behaviouralStatus = BehaviouralCoreLossStatus::FULL_LOSS_BY_SETTING;
            model.network.topology = topology;
            model.network.plan = core_loss_network_plan(magnetic, reference);
            model.emitNetwork = false;
            return model;
        }
        model.behaviouralStatus = BehaviouralCoreLossStatus::NOT_BUILT;
    }
    model.network = calculate_core_shunt_network(magnetic, temperature, topology, reference);
    check_core_shunt_network(magnetic, temperature, model.network);
    bool fitted = model.network.plan.status == CoreLossNetworkStatus::FITTED || model.network.plan.status == CoreLossNetworkStatus::FITTED_ONE_FREQUENCY;
    model.emitNetwork = fitted;
    if (settings.get_circuit_simulator_include_steinmetz_core_loss()) {
        return model;
    }
    if (!settings.get_circuit_simulator_automatic_behavioural_core_loss()) {
        model.behaviouralStatus = BehaviouralCoreLossStatus::OFF_BY_SETTING;
        return model;
    }
    if (fitted && is_eddy_source(model.network.plan.source)) {
        model.behavioural = calculate_gse_core_loss_params(magnetic, frequency, temperature, GseCoreLossPart::HYSTERESIS, reference);
        require_smoothing_voltage(model.behavioural);
        model.behaviouralStatus = model.behavioural.is_valid() ? BehaviouralCoreLossStatus::HYSTERESIS_PART : BehaviouralCoreLossStatus::NOT_BUILT;
        return model;
    }
    if (fitted) {
        model.behaviouralStatus = BehaviouralCoreLossStatus::OFF_NETWORK_CARRIES_THE_LOSS;
        return model;
    }
    model.behavioural = calculate_gse_core_loss_params(magnetic, frequency, temperature, GseCoreLossPart::FULL, reference);
    require_smoothing_voltage(model.behavioural);
    model.behaviouralStatus = model.behavioural.is_valid() ? BehaviouralCoreLossStatus::FULL_LOSS : BehaviouralCoreLossStatus::NOT_BUILT;
    return model;
}

std::vector<std::string> core_loss_model_comment_lines(const CoreLossModel& model, Magnetic magnetic) {
    // ABT #2522: what the netlist's core-loss model is, naming the enums; every exporter writes these lines in its own
    // comment syntax. A reader decides on the enum names, never on the prose.
    std::vector<std::string> lines;
    const auto& plan = model.network.plan;
    auto materialName = require_single_line_text(magnetic.get_core().resolve_material().get_name(), "material name");
    std::string ids = "CoreLossNetworkSource::" + std::string(magic_enum::enum_name(plan.source)) +
                      ", CoreLossNetworkStatus::" + std::string(magic_enum::enum_name(plan.status));
    // The flux the export was given (Alf, 2026-11-26: every netlist states it, or that there is none).
    if (plan.reference) {
        const auto& reference = plan.reference.value();
        std::string line = "Core-loss reference flux (CoreLossReferenceFluxOrigin::" + std::string(magic_enum::enum_name(reference.origin)) + "): B_pk " +
                           to_string(reference.magneticFluxDensityAcPeak, 6) + " T";
        if (reference.frequency) {
            line += " at " + to_string(reference.frequency.value(), 6) + " Hz";
        }
        if (reference.magneticFluxDensityDcBias) {
            line += ", DC bias B_dc " + to_string(reference.magneticFluxDensityDcBias.value(), 6) + " T";
        }
        if (reference.lineFrequency) {
            line += "; line-cycle operating point: switching ripple (half peak-to-peak) at the line-current peak, switching frequency " +
                    to_string(reference.frequency.value(), 6) + " Hz, line frequency " + to_string(reference.lineFrequency.value(), 6) + " Hz";
        }
        lines.push_back(line);
    }
    else {
        lines.push_back("Core-loss reference flux: none given (no operating point, no flux); only flux-independent loss forms are exported");
    }
    if (plan.status == CoreLossNetworkStatus::FITTED_ONE_FREQUENCY && model.emitNetwork) {
        lines.push_back("Core-loss network: one resistor in parallel with Lmag, " + to_string(model.network.coefficients.front(), 6) + " Ohm (" + ids +
                        ", material " + materialName + "): the loss factor's loss at " + to_string(model.network.windowStart, 6) +
                        " Hz, its only frequency; valid near that frequency only");
    }
    else if (plan.status != CoreLossNetworkStatus::FITTED) {
        std::string why;
        switch (plan.status) {
            case CoreLossNetworkStatus::NO_LOSS_DATA: why = "has no loss data"; break;
            case CoreLossNetworkStatus::UNSUPPORTED_LOSS_FORM: why = "has only a loss form the network is not built from (Roshen coefficients or loss points)"; break;
            default: break;
        }
        lines.push_back("Core-loss network: none (" + ids + "): material " + materialName + " " + why);
    }
    else if (!model.emitNetwork) {
        lines.push_back("Core-loss network: not emitted (" + ids + "): the behavioural element carries the whole loss");
    }
    else {
        std::string line = "Core-loss network fitted over " + to_string(model.network.windowStart, 6) + " Hz to " + to_string(model.network.windowStop, 6) +
                           " Hz (" + ids + ", material " + materialName + ")";
        if (is_eddy_source(plan.source)) {
            line += ": the eddy-current term, exactly f^2 B^2, valid at any flux";
        }
        lines.push_back(line);
        if (is_power_law_source(plan.source)) {
            double reference = plan.referenceFluxDensity.value();
            auto factors = [&](double fluxDensity) {
                double a = std::pow(fluxDensity / reference, plan.minimumFluxExponent - 2);
                double b = std::pow(fluxDensity / reference, plan.maximumFluxExponent - 2);
                return to_string(std::min(a, b), 4) + (a == b ? "" : " to " + to_string(std::max(a, b), 4));
            };
            std::string exponents = to_string(plan.minimumFluxExponent, 5) +
                                    (plan.minimumFluxExponent == plan.maximumFluxExponent ? "" : " to " + to_string(plan.maximumFluxExponent, 5));
            std::string origin = plan.reference ? "the reference flux" : "1 T, the law taken as exactly B^2 (no reference flux given)";
            lines.push_back("Core-loss network R_s evaluated at B_ref = " + to_string(reference, 6) +
                            " T (" + origin + "), flux exponent b = " + exponents +
                            "; at flux B the loss is R_s (B/B_ref)^(b-2) times this network's: x" + factors(0.010) + " at 10 mT, x" + factors(0.300) + " at 300 mT");
        }
    }
    std::string behaviouralIds = "BehaviouralCoreLossStatus::" + std::string(magic_enum::enum_name(model.behaviouralStatus));
    if (model.emitBehavioural()) {
        const auto& p = model.behavioural;
        lines.push_back("Behavioural core loss: on (" + behaviouralIds + ", GseCoreLossPart::" + std::string(magic_enum::enum_name(p.part)) +
                        ", method " + std::string(magic_enum::enum_name(p.method)) + "): local power law k f^alpha B^beta at " + to_string(p.frequency, 6) +
                        " Hz, B " + to_string(p.referenceFluxDensity, 6) +
                        (p.reference ? " T (the reference flux)" : " T (exact power law in B, any B gives it)") + ": k " + to_string(p.k, 6) + ", alpha " + to_string(p.alpha, 5) +
                        ", beta " + to_string(p.beta, 5));
    }
    else if (model.behaviouralStatus == BehaviouralCoreLossStatus::UNSUPPORTED_BY_SIMULATOR) {
        std::string missing = !model.emitNetwork ? "the netlist has no core loss"
                            : is_eddy_source(plan.source) ? "the netlist's core loss is the eddy-current part only; the hysteresis part is missing"
                            : "the network carries the loss";
        lines.push_back("Behavioural core loss: not emitted (" + behaviouralIds + "): this simulator's export has no element for it; " + missing);
    }
    else {
        std::string reason = model.behaviouralStatus == BehaviouralCoreLossStatus::NOT_BUILT
            ? ", GseCoreLossStatus::" + std::string(magic_enum::enum_name(model.behavioural.status)) : "";
        lines.push_back("Behavioural core loss: off (" + behaviouralIds + reason + ")");
    }
    return lines;
}


std::string emit_gse_core_loss_spice(
    const GseCoreLossParams& params,
    const std::string& windingIndex,
    const std::string& nodeIn,
    const std::string& nodeOut,
    bool quoteExpression) {

    if (!params.is_valid()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Behavioural core loss: the element's parameters are " +
                                    std::string(magic_enum::enum_name(params.status)) + "; nothing to emit");
    }
    if (!params.smoothingVoltage || !params.referencePeakVoltage) {
        // calculate_core_loss_model throws MissingCoreLossReferenceFluxException before an element without V0 is planned.
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Behavioural core loss: the element has no smoothing voltage V0 (no reference flux); nothing to emit");
    }
    std::string fluxNode = "Node_Bflux_" + windingIndex;
    // Smooth (Lipschitz) realization of I = gc*sgn(V_L)*|V_L|^(alpha-1)*|lambda|^(beta-alpha),
    // written as V_L*(V_L^2+V0^2)^((alpha-2)/2) * (lambda^2+epsL^2)^((beta-alpha)/2); for alpha = 1 (the
    // Micrometals and POCO hysteresis terms) that is sign(V_L) as V_L/sqrt(V_L^2+V0^2). The raw form is a current
    // step (alpha = 1) or an infinite slope (alpha < 2) at every voltage zero and stalls the transient ("timestep
    // too small"). V0 is 1 % of the design's peak winding voltage (GseCoreLossParams::smoothingVoltage, ABT #2522),
    // so the loss it removes scales with the design, not with a fixed voltage.
    double halfAlphaM2 = (params.alpha - 2.0) / 2.0;
    double halfBetaMAlpha = (params.beta - params.alpha) / 2.0;
    const double epsV2 = params.smoothingVoltage.value() * params.smoothingVoltage.value();
    const double epsL2 = 1e-18;  // (1 nWb)^2 flux-linkage floor
    std::string vL = "V(" + nodeIn + "," + nodeOut + ")";
    std::string expr = to_string_significant(params.gc) + "*" + vL +
        "*pow(" + vL + "*" + vL + "+" + to_string_significant(epsV2) + "," + to_string_significant(halfAlphaM2) + ")" +
        "*pow(V(" + fluxNode + ")*V(" + fluxNode + ")+" + to_string_significant(epsL2) + "," +
        to_string_significant(halfBetaMAlpha) + ")";
    std::string q = quoteExpression ? "'" : "";

    std::string s;
    s += "* Behavioural GSE core loss (winding " + windingIndex +
         "): p=k1*|dB/dt|^alpha*|B|^(beta-alpha)\n";
    s += "* alpha=" + to_string(params.alpha, 4) + " beta=" + to_string(params.beta, 4) +
         " gc=" + to_string(params.gc, 15) + "\n";
    s += "* sign(V) smoothed as V/sqrt(V^2+V0^2): V0=" + to_string(params.smoothingVoltage.value(), 6) + " V = " +
         to_string(100 * GseCoreLossParams::smoothingFraction, 3) + " % of the reference peak winding voltage " +
         to_string(params.referencePeakVoltage.value(), 6) + " V (N*Ae*2*pi*f*B_ref)\n";
    // Flux linkage lambda = integral(V_L) dt : winding voltage integrated into a 1 F cap node.
    s += "Gcl_flux_" + windingIndex + " 0 " + fluxNode + " " + nodeIn + " " + nodeOut + " 1\n";
    s += "Ccl_flux_" + windingIndex + " " + fluxNode + " 0 1\n";
    s += "Rcl_flux_" + windingIndex + " " + fluxNode + " 0 1e12\n";  // keep the flux node non-floating
    s += "Bcloss_" + windingIndex + " " + nodeIn + " " + nodeOut + " I=" + q + expr + q + "\n";
    return s;
}


} // namespace OpenMagnetics

