#pragma once
#include "Constants.h"
#include "Definitions.h"
#include "support/Utils.h"

#include "constructive_models/Core.h"
#include "physical_models/HysteresisOperator.h"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numbers>
#include <streambuf>
#include <vector>

using namespace MAS;

namespace OpenMagnetics {

enum class CoreLoopPropertyTier {
    MATERIAL,      // the material's own MAS value
    CLASS,         // the sourced members of its class (material type + composition)
    MATERIAL_TYPE  // the sourced members of its material type (proprietary or missing composition, or an empty class)
};

/**
 * @brief How a remanence or coercive force that MAS does not carry was estimated (ABT #1951).
 */
struct CoreLoopPropertyEstimate {
    CoreLoopPropertyTier tier;
    // The pool the estimate was drawn from, e.g. "class FERRITE MN_ZN",
    // "material type NANOCRYSTALLINE, round loop (initial permeability from 15000)".
    std::string pool;
    // Remanence: the pool's Br/Bs (the loop squareness of the class), applied to the material's own Bs.
    // Coercive force: the pool's Hc in A/m at the default ambient temperature.
    double classValue;
    std::vector<std::string> sourceMaterials;
    size_t numberDocuments = 0;
    size_t numberDataPoints = 0;
    std::string method;
};

/**
 * @brief A core material's remanence (T) or coercive force (A/m) at one temperature, and whether it
 * is the material's own value or an estimate.
 */
struct CoreLoopProperty {
    double value;
    CoreLoopPropertyTier tier;
    // Engaged if and only if MAS carries no value of this property for the material.
    std::optional<CoreLoopPropertyEstimate> estimate;
    bool is_estimated() const { return estimate.has_value(); }
};

/**
 * @brief THE resolvers of the remanence and coercive force the Roshen hysteresis loop is fitted
 * through (Alf, 2026-10-18, ABT #1951, approved like the heat-conductivity estimator of ABT #1752/#1753).
 *
 * The material's own MAS data always wins (Core::get_remanence / Core::get_coercive_force). Without
 * it, a flagged estimate from the materials of its class that carry a sourced value:
 * remanence = (median Br/Bs of the class) x the material's own Bs(T); coercive force = the median
 * Hc of the class at the default ambient temperature, going linearly to zero at the material's
 * Curie temperature past it (as tabulated data does, ABT #1736). Tiers, first that applies:
 * CLASS (material type + a physical composition), MATERIAL_TYPE. A NANOCRYSTALLINE material pools
 * only the members of its own loop family, flat loop (initial permeability below 15000) or round loop
 * (from 15000), never the other family's (Alf, 2026-10-19; derivation in AmplitudePermeability.cpp).
 * A value is sourced when a
 * non-retracted, non-derived provenance entry names the field and cites a document, or, for a value
 * no provenance entry names, when its record cites the maker's datasheet. Every number is taken
 * from MAS at call time; nothing is hardcoded. An estimate logs one WARNING per material and property.
 * Throws MaterialException(MATERIAL_DATA_MISSING) when neither the class nor the material type has a
 * sourced member (the class's loop is unknown), and MATERIAL_INVALID_PROPERTY for a pooled value
 * that is not a finite positive number.
 */
CoreLoopProperty resolve_core_material_remanence(const CoreMaterial& coreMaterial, double temperature);
CoreLoopProperty resolve_core_material_coercive_force(const CoreMaterial& coreMaterial, double temperature);

class AmplitudePermeability {
    private:
    protected:
    public:
        static std::optional<double> get_amplitude_permeability(const CoreMaterial& coreMaterial, std::optional<double> magneticFluxDensityPeak, std::optional<double> magneticFieldStrengthPeak, double temperature=defaults.ambientTemperature);
        static std::optional<double> get_amplitude_permeability(std::string coreMaterialName, std::optional<double> magneticFluxDensityPeak, std::optional<double> magneticFieldStrengthPeak, double temperature=defaults.ambientTemperature);

        // SECANT amplitude permeability mu_a(B_pk) = B_pk / (mu0 H_pk) on the normal magnetisation curve,
        // the locus of the tips of symmetric minor loops: what a sine drive of peak B_pk sees. (The function
        // above is a different quantity, a slope near the loop tip, used for DC bias.)
        // Source: the material's measured bhCycle when MAS has one at exactly this temperature, otherwise the
        // Roshen loop built from its own Bsat, Hsat, Br and Hc at this temperature. A symmetric minor loop is the
        // major loop's two branches shifted towards each other until they meet, so its tip lies on the mean of
        // the branches at equal H: B_n(H) = (B_up(H) + B_down(H)) / 2.
        // Throws (CALCULATION_INVALID_INPUT) for B_pk <= 0 and outside the curve's range. Never extrapolates.
        static double get_secant_amplitude_permeability(const CoreMaterial& coreMaterial, double magneticFluxDensityPeak, double temperature);
        // the [lowest, highest] peak flux density get_secant_amplitude_permeability answers for (Roshen: 0 .. Bsat)
        static std::pair<double, double> get_secant_amplitude_permeability_range(const CoreMaterial& coreMaterial, double temperature);
        // which source the function above uses for this material and temperature
        static bool secant_amplitude_permeability_uses_measured_loop(const CoreMaterial& coreMaterial, double temperature);

        // ABT #2814: the rate-independent hysteresis operator of a material (HysteresisOperator.h: Lorentzian
        // Preisach plus a reversible curve, with remanence, coercivity and closed minor loops). Its loop data at this
        // temperature: Bsat and Hsat (Core::get_magnetic_flux_density_saturation / _field_strength_saturation), Br and
        // Hc (Core::get_remanence / get_coercive_force) and mu_i (InitialPermeability::get_initial_permeability).
        // Throws MATERIAL_DATA_MISSING for a property MAS does not have.
        static Hysteresis::LoopData get_hysteresis_loop_data(const CoreMaterial& coreMaterial, double temperature);
        // the operator identified from that loop data with the shape the measured MAS loops favour
        // (Hysteresis::kPreisachShape), starting demagnetised. Throws INVALID_CORE_MATERIAL_DATA when the data cannot
        // form such a loop (e.g. Br at or above Bsat - mu0 Hsat).
        static Hysteresis::LorentzianPreisach get_hysteresis_operator(const CoreMaterial& coreMaterial, double temperature);

};

class BHLoopModel {
  private:
  protected:

  public:
    BHLoopModel() = default;
    virtual ~BHLoopModel() = default;
    virtual std::pair<Curve2D, Curve2D> get_hysteresis_loop(std::string coreMaterialName,
                                                            double temperature,
                                                            std::optional<double> magneticFluxDensityPeak,
                                                            std::optional<double> magneticFieldStrengthPeak) = 0;

    virtual std::pair<Curve2D, Curve2D> get_hysteresis_loop(const CoreMaterial& coreMaterial,
                                                            double temperature,
                                                            std::optional<double> magneticFluxDensityPeak,
                                                            std::optional<double> magneticFieldStrengthPeak) = 0;
};

// Based on Ferrite Core Loss for Power Magnetic Components Design and
// A Practical, Accurate and Very General Core Loss Model for Nonsinusoidal Waveforms by Waseem Roshen
// https://sci-hub.st/10.1109/20.278656
// https://sci-hub.st/10.1109/TPEL.2006.886608
class BHLoopRoshenModel : public BHLoopModel {
  private:
    std::string _modelName = "Roshen";
  public:
    std::pair<Curve2D, Curve2D> get_hysteresis_loop(std::string coreMaterialName,
                                                    double temperature,
                                                    std::optional<double> magneticFluxDensityPeak,
                                                    std::optional<double> magneticFieldStrengthPeak);
    std::pair<Curve2D, Curve2D> get_hysteresis_loop(const CoreMaterial& coreMaterial,
                                                    double temperature,
                                                    std::optional<double> magneticFluxDensityPeak,
                                                    std::optional<double> magneticFieldStrengthPeak);
    // The first two points of get_hysteresis_loop(coreMaterial, temperature, nullopt, magneticFieldStrengthPeak)'s upper
    // path, the only ones get_amplitude_permeability reads, computed as the loop computes them (the same field points,
    // the same branch values and the same shift), without the rest of the loop. Empty when the path has fewer than two.
    std::optional<std::array<std::pair<double, double>, 2>> get_hysteresis_loop_upper_path_start(const CoreMaterial& coreMaterial,
                                                                                                 double temperature,
                                                                                                 double magneticFieldStrengthPeak);
    // B on the major loop's upper or lower branch at field H (Roshen's two half-loop hyperbolas,
    // parameters from get_major_loop_parameters)
    static double major_loop_flux_density(double magneticFieldStrength, bool upper, double coerciveForce,
                                          double a1, double b1, double b2);
    // The secant amplitude permeability's branch shape, B = Bm u / (1 + u^n)^(1/n), u = (H +- Hc) / H0, n = 1.75
    // (Roshen's hyperbola is n = 1; see AmplitudePermeability.cpp). Bm, H0 ("fluxDensityScale", "fieldScale") from
    // Br and (Hsat, Bsat). Used only by get_secant_amplitude_permeability.
    static double knee_loop_flux_density(double magneticFieldStrength, bool upper, double coerciveForce,
                                         double fluxDensityScale, double fieldScale);
    static std::map<std::string, double> get_knee_loop_parameters(double saturationMagneticFieldStrength,
                                                                  double saturationMagneticFluxDensity,
                                                                  double coerciveForce, double remanence);
    std::map<std::string, double> get_major_loop_parameters(double saturationMagneticFieldStrength,
                                                            double saturationMagneticFluxDensity,
                                                            double coerciveForce,
                                                            double remanence);

};

} // namespace OpenMagnetics