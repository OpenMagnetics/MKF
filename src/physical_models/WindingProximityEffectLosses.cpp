#include "physical_models/WindingSkinEffectLosses.h"
#include "WindingProximityEffectLosses.h"
#include "physical_models/WindingLossesDowellKernels.h"
#include <magic_enum.hpp>
#include "physical_models/WindingOhmicLosses.h"
#include "physical_models/Resistivity.h"
#include "physical_models/MagneticField.h"
#include "Defaults.h"

#include "support/EigenPrivate.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <array>
#include <mutex>
#include <limits>
#include <map>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numbers>
#include <numeric>
#include <streambuf>
#include <vector>
#include "support/Exceptions.h"
#include "support/Logger.h"

namespace OpenMagnetics {

// ABT #1188: the edge-crowding factor C(a, b) derived above — the surface integral for a
// perfectly conducting ellipse of semi-axes a (wide/2) and b (thin/2) in a transverse field,
// normalised by the wide dimension so it enters the loss expression where the fitted constant
// used to sit. Integrated numerically with fixed-count Simpson over a quarter period (the
// integrand is even and pi-periodic), which is deterministic and needs no elliptic-integral
// special functions; 400 intervals converges to better than 1e-9 for every aspect ratio the
// wire catalogue contains, and the result is a pure function of the two dimensions.
// ============================================================================
// ABT #1188: the EXCLUSION FACTOR of a conductor's own cross-section.
//
// A conductor thicker than a skin depth excludes the field: the eddy currents it induces cancel
// the incident field inside the metal and crowd the remainder onto the surface, concentrated at
// the edges. The loss is then the surface-resistance integral over the contour,
//     P = 1/2 (rho/delta) * CONTOUR-INTEGRAL H_s^2 dl
// and normalising by the wide dimension gives a dimensionless factor C that depends ONLY on the
// conductor's aspect ratio (verified scale-invariant to 1e-9).
//
// THE CONTOUR IS THE STADIUM, which is the cross-section real rectangular magnet wire has -- a
// rectangle with semicircular ends, the rounded-edge geometry the MAS wire table records as
// edgeRadius. It is NOT the confocal ellipse: the ellipse has a closed form and was used first
// for that reason, but its radius of curvature at the tip is thin^2/(2*wide), i.e. ASPECT times
// sharper than the stadium's fixed thin/2 cap, so it over-crowds the edges by a margin that grows
// as fast as the aspect ratio. Measured against 2D FEM (OMFEM, stadium mesh, uniform transverse
// field): the ellipse form reads 1.00 of FEM at 2:1 but 1.31 at 96:1, while the stadium below
// reads 1.03 to 0.92 over the same range. A planar trace is ~96:1, so the ellipse is not usable
// there and this is not a refinement.
//
// The stadium has no closed form, so the exterior problem is solved directly: Hess-Smith
// constant-strength source panels for the 2D exterior Neumann problem (H = -grad phi,
// laplacian phi = 0 outside, dphi/dn = 0 on a perfect flux excluder), with the influence of each
// panel integrated EXACTLY in panel-local coordinates. Validated against the two cases whose
// answer is known independently: a circle returns 2*pi to four decimals, and an ellipse mesh
// returns the closed-form ellipse integral to 3e-5 relative.
//
// NO CONSTANT HERE IS FITTED TO ANYTHING. This replaces a hard-coded 8.0 that had been
// calibrated against a single FEM run on a single 20 x 0.209 mm planar trace; FEM is used to
// CHECK this factor, never to set it.
// ============================================================================
namespace {

// Panels graded two ways, because getting only one right diverges at high aspect:
//  - the CAPS carry all the crowding and need a fixed panel count regardless of aspect (uniform
//    arclength sampling starves them: a 96:1 stadium is 98% straight face);
//  - the FLATS must transition SMOOTHLY into the cap panel size, or adjacent panels differ by
//    ~100x at the junction and collocation loses conditioning exactly where the field turns.
std::vector<std::pair<double, double>> stadium_contour(double aspect, size_t capPanels, double growth) {
    const double r = 0.5;                    // unit thin dimension; C is scale-invariant
    const double flat = aspect - 1.0;        // wide = aspect, so each face is (wide - thin)
    const double capPanel = std::numbers::pi * r / double(capPanels);
    std::vector<double> edges{0.0};
    if (flat > 0) {
        const double half = flat / 2;
        std::vector<double> sizes;
        double s = capPanel, total = 0;
        while (total < half && sizes.size() < 4000) {
            sizes.push_back(s); total += s; s *= growth;
        }
        double cum = 0;
        const double scale = half / total;
        for (double size : sizes) { cum += size * scale; edges.push_back(cum); }
    }
    std::vector<std::pair<double, double>> v;
    const double half = flat / 2;
    auto face = [&](double xStart, double direction, double y) {
        for (size_t i = 0; i + 1 < edges.size(); ++i) {
            v.emplace_back(xStart + direction * edges[i], y);
        }
        for (size_t i = edges.size() - 1; i > 0; --i) {
            v.emplace_back(xStart + direction * (flat - edges[i]), y);
        }
    };
    face(-half, +1, -r);
    for (size_t i = 0; i < capPanels; ++i) {
        const double a = -std::numbers::pi / 2 + double(i) / double(capPanels) * std::numbers::pi;
        v.emplace_back(half + r * cos(a), r * sin(a));
    }
    face(+half, -1, +r);
    for (size_t i = 0; i < capPanels; ++i) {
        const double a = std::numbers::pi / 2 + double(i) / double(capPanels) * std::numbers::pi;
        v.emplace_back(-half + r * cos(a), r * sin(a));
    }
    // Drop coincident vertices: a zero-length panel makes the whole solve NaN.
    std::vector<std::pair<double, double>> out;
    for (const auto& p : v) {
        if (out.empty() || hypot(p.first - out.back().first, p.second - out.back().second) > 1e-12) {
            out.push_back(p);
        }
    }
    return out;
}

// The exclusion factor of a stadium for each requested field direction (field along the wide axis, field
// across it). The collocation matrices and their LU factorisation depend only on the contour, not on the
// field direction, so they are built and factorised once and solved for each direction's right-hand side
// separately: each direction's arithmetic is exactly that of a solve of its own.
std::vector<double> solve_exclusion_factors(double aspect, const std::vector<bool>& fieldsAlongWide, size_t capPanels = 200) {
    const auto verts = stadium_contour(aspect, capPanels, 1.12);
    const size_t n = verts.size();
    if (n < 8) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "The stadium contour for aspect " + std::to_string(aspect) + " has too few panels");
    }
    Eigen::MatrixXd tangentX(n, 1), tangentY(n, 1), normalX(n, 1), normalY(n, 1), length(n, 1);
    Eigen::MatrixXd midX(n, 1), midY(n, 1), startX(n, 1), startY(n, 1);
    for (size_t i = 0; i < n; ++i) {
        const auto& p1 = verts[i];
        const auto& p2 = verts[(i + 1) % n];
        const double dx = p2.first - p1.first, dy = p2.second - p1.second;
        const double len = hypot(dx, dy);
        length(i) = len;
        tangentX(i) = dx / len; tangentY(i) = dy / len;
        normalX(i) = tangentY(i); normalY(i) = -tangentX(i);     // outward for a CCW contour
        midX(i) = 0.5 * (p1.first + p2.first); midY(i) = 0.5 * (p1.second + p2.second);
        startX(i) = p1.first; startY(i) = p1.second;
    }
    Eigen::MatrixXd influence(n, n);
    Eigen::MatrixXd tangentialInfluence(n, n);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            double gx, gy;
            if (i == j) {
                gx = 0.5 * normalX(j);          // self term: u_local = 0, v_local = 1/2
                gy = 0.5 * normalY(j);
            }
            else {
                const double dx = midX(i) - startX(j), dy = midY(i) - startY(j);
                const double xl = dx * tangentX(j) + dy * tangentY(j);
                const double yl = dx * normalX(j) + dy * normalY(j);
                const double r1 = hypot(xl, yl);
                const double r2 = hypot(xl - length(j), yl);
                const double uLocal = log(r1 / r2) / (2 * std::numbers::pi);
                const double vLocal = (atan2(yl, xl - length(j)) - atan2(yl, xl)) / (2 * std::numbers::pi);
                gx = uLocal * tangentX(j) + vLocal * normalX(j);
                gy = uLocal * tangentY(j) + vLocal * normalY(j);
            }
            influence(i, j) = gx * normalX(i) + gy * normalY(i);
            tangentialInfluence(i, j) = gx * tangentX(i) + gy * tangentY(i);
        }
    }
    const Eigen::PartialPivLU<Eigen::MatrixXd> lu = influence.partialPivLu();
    std::vector<double> factors;
    for (bool fieldAlongWide : fieldsAlongWide) {
        const double ex = fieldAlongWide ? 1.0 : 0.0;
        const double ey = fieldAlongWide ? 0.0 : 1.0;
        Eigen::VectorXd rhs(n);
        for (size_t i = 0; i < n; ++i) {
            rhs(i) = -(normalX(i) * ex + normalY(i) * ey);
        }
        const Eigen::VectorXd sigma = lu.solve(rhs);
        const Eigen::VectorXd induced = tangentialInfluence * sigma;
        double integral = 0;
        for (size_t i = 0; i < n; ++i) {
            const double tangential = (tangentX(i) * ex + tangentY(i) * ey) + induced(i);
            integral += tangential * tangential * length(i);
        }
        factors.push_back(integral / aspect);   // normalised by the wide dimension (thin == 1)
    }
    return factors;
}

double solve_exclusion_factor(double aspect, bool fieldAlongWide, size_t capPanels = 200) {
    return solve_exclusion_factors(aspect, {fieldAlongWide}, capPanels).front();
}


// The factor depends ONLY on the aspect ratio (scale-invariant to 1e-9, verified), and is smooth
// in log(aspect), so a 25-point table over 1..200 interpolates to +-0.05%. That keeps the per-call
// cost a lookup rather than a 200x200 solve: the WireAdviser sweeps many wire sizes, each its own
// aspect, and a solve per size would dominate the sweep. Aspects beyond the table (ordinary foil:
// 0.1 x 33 mm is 330) solve directly, once per exact (aspect, orientation) pair: the solve is a
// dense ~700-panel collocation system costing ~35 ms, and the Martinez kernel asks for the same
// pair for every turn, harmonic, loss-temperature iteration and material a caller ranks (ABT #1914,
// a foil design took > 9 min uncached). The memo is keyed on the exact double, so the value is
// bit-identical to an uncached solve.
double cached_direct_exclusion_factor(double aspect, bool fieldAlongLong) {
    static std::mutex cacheMutex;
    static std::map<std::pair<double, bool>, double> cache;
    const auto key = std::make_pair(aspect, fieldAlongLong);
    {
        std::lock_guard<std::mutex> lock(cacheMutex);
        auto found = cache.find(key);
        if (found != cache.end()) {
            return found->second;
        }
    }
    // Solve outside the lock: two threads racing on one key both compute the same deterministic
    // value, and the second insert is a no-op.
    const double factor = solve_exclusion_factor(aspect, fieldAlongLong);
    std::lock_guard<std::mutex> lock(cacheMutex);
    cache.emplace(key, factor);
    return factor;
}

double stadium_exclusion_factor(double wideDimension, double thinDimension, bool fieldAlongWide) {
    if (!(wideDimension > 0) || !(thinDimension > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
            "The exclusion factor needs both conductor dimensions to be positive, got " +
            std::to_string(wideDimension) + " x " + std::to_string(thinDimension) + " m");
    }
    // The two arguments are the conductor's dimensions IN THE CALLER'S ORIENTATION, not sorted by
    // size: callers pass the dimension along the wide FACE first (height for a foil, width
    // otherwise), and a tall-thin rectangular wire legitimately has that dimension the SMALLER of
    // the two. The stadium's caps always sit on the ends of its LONG axis, so map the caller's
    // orientation onto the geometry instead of assuming an ordering (97 tests threw on that
    // assumption before it was fixed).
    const double longDimension = std::max(wideDimension, thinDimension);
    const double shortDimension = std::min(wideDimension, thinDimension);
    const bool firstIsLong = wideDimension >= thinDimension;
    const bool fieldAlongLong = firstIsLong ? fieldAlongWide : !fieldAlongWide;
    const double aspect = longDimension / shortDimension;
    // solve_exclusion_factor normalises the contour integral by the LONG dimension, while the
    // caller multiplies the result back by the dimension it passed FIRST. Re-normalise so the
    // product is the same integral either way.
    const double renormalise = longDimension / wideDimension;
    constexpr double kMinAspect = 1.0;
    constexpr double kMaxAspect = 200.0;
    constexpr size_t kPoints = 25;
    if (aspect > kMaxAspect) {
        return renormalise * cached_direct_exclusion_factor(aspect, fieldAlongLong);
    }
    // Each table point is solved the first time an aspect needs it (both field directions together, they
    // share the solve's matrices), so a run solves only the brackets its conductors fall in; a point's
    // value is the same solve whenever it is made.
    struct Table {
        std::vector<double> logAspect;
        std::array<std::once_flag, kPoints> built;
        std::array<double, kPoints> perpendicular, parallel;
        Table() {
            for (size_t i = 0; i < kPoints; ++i) {
                logAspect.push_back(log(kMinAspect) + double(i) / double(kPoints - 1) * (log(kMaxAspect) - log(kMinAspect)));
            }
        }
    };
    static Table table;
    auto point = [&](size_t index) {
        std::call_once(table.built[index], [&]() {
            const auto factors = solve_exclusion_factors(exp(table.logAspect[index]), {false, true});
            table.perpendicular[index] = factors[0];
            table.parallel[index] = factors[1];
        });
        return fieldAlongLong ? table.parallel[index] : table.perpendicular[index];
    };
    const double la = log(aspect);
    auto upper = std::upper_bound(table.logAspect.begin(), table.logAspect.end(), la);
    if (upper == table.logAspect.begin()) { return renormalise * point(0); }
    if (upper == table.logAspect.end()) { return renormalise * point(kPoints - 1); }
    const size_t hi = size_t(upper - table.logAspect.begin());
    const size_t lo = hi - 1;
    const double t = (la - table.logAspect[lo]) / (table.logAspect[hi] - table.logAspect[lo]);
    const double valueLo = point(lo);
    const double valueHi = point(hi);
    return renormalise * (valueLo + t * (valueHi - valueLo));
}

}  // namespace


static double fringing_edge_crowding_factor(double wideDimension, double thinDimension) {
    // ABT #1188: the edge-crowding coefficient of the gap-fringing kernel IS the exclusion factor
    // of the conductor's own cross-section, so it comes from the same stadium solve. It replaced a
    // hard-coded 8.0 calibrated to one FEM run on one 20 x 0.209 mm planar trace -- a constant
    // cannot be right here, because edge crowding depends on the aspect ratio: this returns 5.83
    // for a 2:1 bar and 7.09 for that 96:1 trace. Against 2D OMFEM on the One_Turn_Planar fixture
    // at 200 kHz it moves MKF from 1.78x FEM to 1.25x.
    return stadium_exclusion_factor(wideDimension, thinDimension, false);
}



// PERF-003: Cached ResistivityModel to avoid repeated factory() calls
inline std::shared_ptr<ResistivityModel>& get_cached_resistivity_model() {
    static std::shared_ptr<ResistivityModel> m = ResistivityModel::factory(ResistivityModels::WIRE_MATERIAL);
    return m;
}
// PERF-002: Composite hash to avoid collisions when wire has no name
std::shared_ptr<WindingProximityEffectLossesModel>  WindingProximityEffectLossesModel::factory(WindingProximityEffectLossesModels modelName){
    if (modelName == WindingProximityEffectLossesModels::ROSSMANITH) {
        return std::make_shared<WindingProximityEffectLossesRossmanithModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::WANG) {
        return std::make_shared<WindingProximityEffectLossesWangModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::FERREIRA) {
        return std::make_shared<WindingProximityEffectLossesFerreiraModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::ALBACH) {
        return std::make_shared<WindingProximityEffectLossesAlbachModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::LAMMERANER) {
        return std::make_shared<WindingProximityEffectLossesLammeranerModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::MARTINEZ) {
        return std::make_shared<WindingProximityEffectLossesMartinezModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::EWALD) {
        return std::make_shared<WindingProximityEffectLossesEwaldModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::DOWELL) {
        return std::make_shared<WindingProximityEffectLossesDowellModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::XI_NAN) {
        return std::make_shared<WindingProximityEffectLossesNanModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::WOJDA) {
        return std::make_shared<WindingProximityEffectLossesWojdaModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::SULLIVAN) {
        return std::make_shared<WindingProximityEffectLossesSullivanModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::BARTOLI) {
        return std::make_shared<WindingProximityEffectLossesBartoliModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::VANDELAC) {
        return std::make_shared<WindingProximityEffectLossesVandelacModel>();
    }
    else if (modelName == WindingProximityEffectLossesModels::WANG_STACKED) {
        return std::make_shared<WindingProximityEffectLossesWangStackedModel>();
    }
    else
        throw ModelNotAvailableException("Unknown wire proximity effect losses mode, available options are: {ROSSMANITH, WANG, FERREIRA, ALBACH, LAMMERANER, DOWELL, XI_NAN, WOJDA, SULLIVAN, BARTOLI, VANDELAC, MARTINEZ, EWALD, WANG_STACKED}");
}

std::shared_ptr<WindingProximityEffectLossesModel> WindingProximityEffectLosses::get_model(WireType wireType, std::optional<WindingProximityEffectLossesModels> modelOverride) {
    // If an explicit model override is provided, use it
    if (modelOverride.has_value()) {
        return WindingProximityEffectLossesModel::factory(modelOverride.value());
    }

    // Check if user has enabled manual model selection
    auto& settings = Settings::GetInstance();
    if (settings.get_coil_enable_user_winding_losses_models()) {
        // Use the user's selected model from Settings
        auto userSelectedModel = settings.get_winding_proximity_effect_losses_model();
        return WindingProximityEffectLossesModel::factory(userSelectedModel);
    }

    // Otherwise, auto-select based on wire type (default behavior)
    switch(wireType) {
        case WireType::ROUND: {
            return WindingProximityEffectLossesModel::factory(WindingProximityEffectLossesModels::FERREIRA);
        }
        case WireType::LITZ: {
            return WindingProximityEffectLossesModel::factory(WindingProximityEffectLossesModels::FERREIRA);
        }
        // ABT #1188: these stay WANG, and the reason is worth recording because the single-
        // conductor evidence pointed the other way. On 26 points against 2D FEM (ONE rectangular
        // conductor in a uniform transverse field, aspect 2:1 to 96:1, both orientations, 100 kHz
        // and 1 MHz) MARTINEZ was the only model inside +-10% everywhere:
        //     MARTINEZ 0.903-1.064 (median 0.990)   WANG     0.468-1.026 (median 0.959)
        //     DOWELL   0.517-1.586                  VANDELAC 0.276-0.848
        //     FERREIRA 0.259-0.793                  ALBACH   0.255-0.783
        // That does NOT transfer to wound geometry. On the 16-parallel planar fixture at 10 kHz,
        // 2D OMFEM says 14.92 W; MARTINEZ says 10134 W and DOWELL 10122 W -- both 679x, because
        // MKF hands them a ~16 kA/m field normal to the trace's wide face, which a 20 x 0.07 mm
        // strip would indeed turn into ~900 W. WANG lands near the truth only because its c*h
        // prefactor divides by h ~ 1e-4. The field is the bug (ABT #139); until it is fixed, the
        // model that is accidentally right beats the models that are faithfully wrong.
        case WireType::PLANAR: {
            return WindingProximityEffectLossesModel::factory(WindingProximityEffectLossesModels::WANG);
        }
        case WireType::RECTANGULAR: {
            return WindingProximityEffectLossesModel::factory(WindingProximityEffectLossesModels::WANG);
        }
        case WireType::FOIL: {
            return WindingProximityEffectLossesModel::factory(WindingProximityEffectLossesModels::WANG);
        }
        default:
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
    }
}

std::optional<double> WindingProximityEffectLossesModel::try_get_proximity_factor(const Wire& wire, double frequency, double temperature) {
    const std::size_t hash = Wire::calculate_loss_factor_cache_key(wire);

    // One lookup per level (each contains() used to be followed by an operator[] search of the same key).
    auto foundWire = _proximityFactorPerWirePerFrequencyPerTemperature.find(hash);
    if (foundWire == _proximityFactorPerWirePerFrequencyPerTemperature.end()) {
        return std::nullopt;
    }
    auto foundFrequency = foundWire->second.find(frequency);
    if (foundFrequency == foundWire->second.end()) {
        return std::nullopt;
    }
    auto foundTemperature = foundFrequency->second.find(temperature);
    if (foundTemperature == foundFrequency->second.end()) {
        return std::nullopt;
    }
    return foundTemperature->second;
}

namespace {
thread_local size_t proximityFactorEvaluations = 0;
}

size_t WindingProximityEffectLossesModel::get_proximity_factor_evaluations() {
    return proximityFactorEvaluations;
}

void WindingProximityEffectLossesModel::set_proximity_factor(const Wire& wire,  double frequency, double temperature, double proximityFactor) {
    ++proximityFactorEvaluations;
    const std::size_t hash = Wire::calculate_loss_factor_cache_key(wire);

    _proximityFactorPerWirePerFrequencyPerTemperature[hash][frequency][temperature] = proximityFactor;

}

double WindingProximityEffectLossesModel::calculate_turn_losses_from_phasors(const Wire& wire, double frequency, std::vector<ComplexFieldPoint> inPhaseData, std::vector<ComplexFieldPoint> quadratureData, double temperature) {
    if (inPhaseData.size() != quadratureData.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Proximity losses: " + std::to_string(inPhaseData.size()) + " in-phase field points but " +
                                    std::to_string(quadratureData.size()) + " quadrature field points");
    }
    // Quadratic form of the field: the time-averaged loss of Re[(Hi + j Hq) e^{jwt}] is
    // loss(Hi) + loss(Hq). An identically zero quadrature field adds exactly nothing.
    double turnLosses = calculate_turn_losses(wire, frequency, std::move(inPhaseData), temperature);
    bool quadratureIsZero = std::all_of(quadratureData.begin(), quadratureData.end(),
        [](const ComplexFieldPoint& point) { return point.get_real() == 0 && point.get_imaginary() == 0; });
    if (!quadratureIsZero) {
        turnLosses += calculate_turn_losses(wire, frequency, std::move(quadratureData), temperature);
    }
    return turnLosses;
}

std::pair<double, std::vector<std::pair<double, double>>> WindingProximityEffectLosses::calculate_proximity_effect_losses_per_meter(const Wire& inputWire, double temperature, std::vector<ComplexField> fields, std::optional<WindingProximityEffectLossesModels> modelOverride, std::optional<std::vector<ComplexField>> quadratureFields, std::optional<double> perpendicularOutlineFactor, std::optional<double> stackSharingNumber) {
    return calculate_proximity_effect_losses_per_meter(get_model(inputWire.get_type(), modelOverride), inputWire, temperature, std::move(fields),
                                                       std::move(quadratureFields), perpendicularOutlineFactor, stackSharingNumber);
}

std::pair<double, std::vector<std::pair<double, double>>> WindingProximityEffectLosses::calculate_proximity_effect_losses_per_meter(const std::shared_ptr<WindingProximityEffectLossesModel>& model, const Wire& inputWire, double temperature, std::vector<ComplexField> fields, std::optional<std::vector<ComplexField>> quadratureFields, std::optional<double> perpendicularOutlineFactor, std::optional<double> stackSharingNumber) {
    if (auto martinezModel = std::dynamic_pointer_cast<WindingProximityEffectLossesMartinezModel>(model)) {
        martinezModel->set_stack_sharing_number(stackSharingNumber);
    }
    if (auto stackedModel = std::dynamic_pointer_cast<WindingProximityEffectLossesWangStackedModel>(model)) {
        if (!perpendicularOutlineFactor) {
            throw InvalidInputException(ErrorCode::MISSING_DATA,
                "WANG_STACKED needs the turn's stack-outline factor, which only the coil geometry gives: evaluate it through calculate_proximity_effect_losses");
        }
        stackedModel->set_perpendicular_outline_factor(perpendicularOutlineFactor.value());
    }
    // A wire stating no conductor count is evaluated as one conductor, on a copy that says so.
    std::optional<Wire> oneConductorWire;
    if (!inputWire.get_number_conductors()) {
        oneConductorWire = inputWire;
        oneConductorWire->set_number_conductors(1);
    }
    const Wire& wire = oneConductorWire ? oneConductorWire.value() : inputWire;
    if (quadratureFields && quadratureFields->size() != fields.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Proximity losses: " + std::to_string(fields.size()) + " in-phase harmonic fields but " +
                                    std::to_string(quadratureFields->size()) + " quadrature harmonic fields");
    }

    double totalProximityEffectLossesPerMeter = 0;
    std::vector<std::pair<double, double>> lossesPerHarmonic;

    auto isWidthSample = [](const ComplexFieldPoint& point) { return point.get_label() && is_width_sample_label(point.get_label().value()); };
    for (size_t fieldIndex = 0; fieldIndex < fields.size(); ++fieldIndex) {
        auto& complexField = fields[fieldIndex];
        auto frequency = complexField.get_frequency();
        // `fields` is this call's own copy: its points are filtered in place.
        auto& dataForThisTurn = complexField.get_mutable_data();

        if (!std::dynamic_pointer_cast<WindingProximityEffectLossesMartinezModel>(model)) {
            for (const auto& point : dataForThisTurn) {
                if (point.get_label() && point.get_label().value() == "cellsample") {
                    throw InvalidInputException(ErrorCode::INVALID_INPUT, "Proximity losses: width-cell samples reached the " + model->methodName +
                                                " model; only the Martinez model books a turn resolved into width cells");
                }
            }
        }
        if (!model->consumes_width_samples()) {
            // Width-resolved samples are only consumed by the Wang flat-conductor
            // model; models that average over the lumped surface points must not
            // see them, or their point-average would be silently skewed.
            dataForThisTurn.erase(std::remove_if(dataForThisTurn.begin(), dataForThisTurn.end(), isWidthSample),
                dataForThisTurn.end());
        }

        double turnLosses;
        if (quadratureFields) {
            auto& quadratureField = quadratureFields.value()[fieldIndex];
            if (quadratureField.get_frequency() != frequency) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "Proximity losses: quadrature field at " + std::to_string(quadratureField.get_frequency()) +
                                            " Hz paired with an in-phase field at " + std::to_string(frequency) + " Hz");
            }
            auto& quadratureDataForThisTurn = quadratureField.get_mutable_data();
            if (!model->consumes_width_samples()) {
                quadratureDataForThisTurn.erase(std::remove_if(quadratureDataForThisTurn.begin(), quadratureDataForThisTurn.end(), isWidthSample),
                    quadratureDataForThisTurn.end());
            }
            turnLosses = model->calculate_turn_losses_from_phasors(wire, frequency, std::move(dataForThisTurn), std::move(quadratureDataForThisTurn), temperature);
        }
        else {
            turnLosses = model->calculate_turn_losses(wire, frequency, std::move(dataForThisTurn), temperature);
        }

        if (std::isnan(turnLosses)) {
            throw NaNResultException("NaN found in proximity effect losses per meter");
        }
        lossesPerHarmonic.push_back(std::pair<double, double>{turnLosses, frequency});
        totalProximityEffectLossesPerMeter += turnLosses;
    }

    return {totalProximityEffectLossesPerMeter, lossesPerHarmonic};
}

// The coil, the losses so far and the field are read in place: the field holds every harmonic's field at every turn point.
WindingLossesOutput WindingProximityEffectLosses::calculate_proximity_effect_losses(const Coil& coil, double temperature, const WindingLossesOutput& windingLossesOutput, const WindingWindowMagneticStrengthFieldPhasorOutput& windingWindowMagneticStrengthFieldOutput, std::optional<WindingProximityEffectLossesModels> modelOverride, std::optional<std::map<WireType, WindingProximityEffectLossesModels>> modelPerWireType, const ParallelCurrentSplit* parallelCurrentSplit) {
    return calculate_proximity_effect_losses_impl(coil, temperature, windingLossesOutput, windingWindowMagneticStrengthFieldOutput.get_field_per_frequency(),
                                                  &windingWindowMagneticStrengthFieldOutput.get_quadrature_field_per_frequency(), modelOverride, modelPerWireType, parallelCurrentSplit);
}

WindingLossesOutput WindingProximityEffectLosses::calculate_proximity_effect_losses(const Coil& coil, double temperature, const WindingLossesOutput& windingLossesOutput, const WindingWindowMagneticStrengthFieldOutput& windingWindowMagneticStrengthFieldOutput, std::optional<WindingProximityEffectLossesModels> modelOverride, std::optional<std::map<WireType, WindingProximityEffectLossesModels>> modelPerWireType, const ParallelCurrentSplit* parallelCurrentSplit) {
    return calculate_proximity_effect_losses_impl(coil, temperature, windingLossesOutput, windingWindowMagneticStrengthFieldOutput.get_field_per_frequency(),
                                                  nullptr, modelOverride, modelPerWireType, parallelCurrentSplit);
}

WindingLossesOutput WindingProximityEffectLosses::calculate_proximity_effect_losses_impl(Coil coil, double temperature, WindingLossesOutput windingLossesOutput, const std::vector<ComplexField>& fieldPerFrequency, const std::vector<ComplexField>* quadratureFieldPerFrequency, std::optional<WindingProximityEffectLossesModels> modelOverride, std::optional<std::map<WireType, WindingProximityEffectLossesModels>> modelPerWireType, const ParallelCurrentSplit* parallelCurrentSplit) {
    if (quadratureFieldPerFrequency && quadratureFieldPerFrequency->size() != fieldPerFrequency.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Proximity losses: " + std::to_string(fieldPerFrequency.size()) + " in-phase harmonic fields but " +
                                    std::to_string(quadratureFieldPerFrequency->size()) + " quadrature harmonic fields");
    }
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Winding does not have turns description");
    }
    auto turns = coil.get_turns_description().value();

    // WANG_STACKED reads each turn's place in its stack from the coil geometry, once.
    std::optional<std::vector<double>> perpendicularOutlineFactorPerTurn;
    // MARTINEZ reads each flat turn's stack sharing number (mutual reaction, ABT #1314 B) from the coil geometry, once.
    std::optional<std::vector<double>> stackSharingNumberPerTurn;
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        std::optional<WindingProximityEffectLossesModels> windingModelOverride = modelOverride;
        if (modelPerWireType && modelPerWireType->contains(coil.get_wire_type(windingIndex))) {
            windingModelOverride = modelPerWireType->at(coil.get_wire_type(windingIndex));
        }
        if (std::dynamic_pointer_cast<WindingProximityEffectLossesMartinezModel>(get_model(coil.get_wire_type(windingIndex), windingModelOverride))) {
            stackSharingNumberPerTurn = WindingProximityEffectLossesMartinezModel::calculate_stack_sharing_numbers(coil);
            break;
        }
    }
    for (size_t windingIndex = 0; windingIndex < coil.get_functional_description().size(); ++windingIndex) {
        std::optional<WindingProximityEffectLossesModels> windingModelOverride = modelOverride;
        if (modelPerWireType && modelPerWireType->contains(coil.get_wire_type(windingIndex))) {
            windingModelOverride = modelPerWireType->at(coil.get_wire_type(windingIndex));
        }
        if (std::dynamic_pointer_cast<WindingProximityEffectLossesWangStackedModel>(get_model(coil.get_wire_type(windingIndex), windingModelOverride))) {
            perpendicularOutlineFactorPerTurn = WindingProximityEffectLossesWangStackedModel::calculate_perpendicular_outline_factors(coil);
            break;
        }
    }

    auto windingLossesPerTurn = windingLossesOutput.get_winding_losses_per_turn().value();

    // A toroid's turns are laid radially and their width and height are read in the turn's rotated frame (the rotation
    // is its polar angle; CoilMesherWangModel::generate_mesh_induced_turn places the samples in the same frame), so the
    // field is read in that frame too: Hx along the turn's width, Hy along its height.
    const bool toroidalTurns = coil.resolve_bobbin().get_winding_window_shape() == WindingWindowShape::ROUND;

    double totalProximityEffectLosses = 0;
    // One model per winding (its override is the winding's wire type's), shared by the winding's turns.
    std::map<size_t, std::shared_ptr<WindingProximityEffectLossesModel>> modelPerWinding;
    std::vector<std::optional<std::vector<std::vector<size_t>>>> pointIndicesPerTurnPerHarmonic(fieldPerFrequency.size());
    // The winding's wire, resolved once for all its turns (the coil does not change in here).
    std::map<int, Wire> wirePerWinding;

    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex)
    {
        const auto& turn = turns[turnIndex];
        int windingIndex = coil.get_winding_index_by_name(turn.get_winding());
        auto foundWire = wirePerWinding.find(windingIndex);
        if (foundWire == wirePerWinding.end()) {
            foundWire = wirePerWinding.emplace(windingIndex, coil.resolve_wire(windingIndex)).first;
        }
        const auto& wire = foundWire->second;
        // ABT #1304: a model set chooses per wire type; a single override applies to every winding.
        std::optional<WindingProximityEffectLossesModels> turnModelOverride = modelOverride;
        if (modelPerWireType) {
            auto wireTypeThisWinding = coil.get_wire_type(windingIndex);
            auto found = modelPerWireType->find(wireTypeThisWinding);
            if (found == modelPerWireType->end()) {
                throw ModelNotAvailableException("The model set has no WindingProximityEffectLossesModels for " +
                                                 std::string(magic_enum::enum_name(wireTypeThisWinding)) + " wire");
            }
            turnModelOverride = found->second;
        }
        double wireLength = turn.get_length();

        // ABT #227.2: a turn with a genuine second plane crossing (CoilMesher samples the
        // field at BOTH crossings for these -- see CoilMesherCenterModel::generate_mesh_
        // induced_turn) sits in a materially different proximity environment at each: the
        // in-window half and the out-of-core/other-window half of a lateral multi-column
        // turn. Classify each solved field point by which crossing coordinate it matches
        // -- NOT by label or turn_length, since not every MagneticFieldStrengthModel
        // implementation propagates those onto its ComplexFieldPoint output, while every
        // one of them propagates `point` (the field's own location, load-bearing for the
        // model itself) -- and weight each crossing's per-meter loss by its own length
        // share instead of billing the whole loop length at one crossing's density. If no
        // point actually matches the secondary coordinate (single-crossing turns, and any
        // wire/model combination that does not emit a second sample), every point stays
        // "primary" and primaryLength stays the full wireLength: byte-identical to the
        // pre-fix behavior.
        // Bind once: the MAS getter returns the nested vectors BY VALUE (repo memory:
        // never chain .value() calls off it), and it used to be called four times here.
        const auto additionalCoordinatesOpt = turn.get_additional_coordinates();
        bool turnHasSecondCrossing = additionalCoordinatesOpt.has_value() &&
            !additionalCoordinatesOpt->empty() &&
            (*additionalCoordinatesOpt)[0].size() >= 2;
        std::vector<double> secondaryCoordinates;
        if (turnHasSecondCrossing) {
            secondaryCoordinates = (*additionalCoordinatesOpt)[0];
        }

        std::vector<ComplexField> primaryFields;
        std::vector<ComplexField> secondaryFields;
        std::vector<ComplexField> primaryQuadratureFields;
        std::vector<ComplexField> secondaryQuadratureFields;
        bool hasSecondaryCrossing = false;
        primaryFields.reserve(fieldPerFrequency.size());
        if (quadratureFieldPerFrequency) {
            primaryQuadratureFields.reserve(fieldPerFrequency.size());
        }
        if (turnHasSecondCrossing) {
            secondaryFields.reserve(fieldPerFrequency.size());
            if (quadratureFieldPerFrequency) {
                secondaryQuadratureFields.reserve(fieldPerFrequency.size());
            }
        }

        for (size_t fieldIndex = 0; fieldIndex < fieldPerFrequency.size(); ++fieldIndex) {
            auto& fieldPerHarmonic = fieldPerFrequency[fieldIndex];
            const std::vector<ComplexFieldPoint>* quadratureHarmonicData = nullptr;
            if (quadratureFieldPerFrequency) {
                quadratureHarmonicData = &(*quadratureFieldPerFrequency)[fieldIndex].get_data();
                if (quadratureHarmonicData->size() != fieldPerHarmonic.get_data().size()) {
                    throw InvalidInputException(ErrorCode::INVALID_INPUT, "Proximity losses: the quadrature field has " + std::to_string(quadratureHarmonicData->size()) +
                                                " points where the in-phase field has " + std::to_string(fieldPerHarmonic.get_data().size()));
                }
            }
            std::vector<ComplexFieldPoint> primaryData;
            std::vector<ComplexFieldPoint> secondaryData;
            std::vector<ComplexFieldPoint> primaryQuadratureData;
            std::vector<ComplexFieldPoint> secondaryQuadratureData;
            // The harmonic's points grouped by the turn they belong to, in their order, built the first time the
            // harmonic is read (by the first turn, which then also refuses a point without a turn index) instead of
            // every turn scanning every point.
            auto& pointsPerTurn = pointIndicesPerTurnPerHarmonic[fieldIndex];
            if (!pointsPerTurn) {
                pointsPerTurn.emplace(turns.size());
                for (size_t pointIndex = 0; pointIndex < fieldPerHarmonic.get_data().size(); ++pointIndex) {
                    const auto turnIndexOfPoint = fieldPerHarmonic.get_data()[pointIndex].get_turn_index();
                    if (!turnIndexOfPoint) {
                        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Missing turn index in field point");
                    }
                    // A point of no turn of this coil belongs to none (each turn took the points whose index equals it).
                    if (turnIndexOfPoint.value() >= 0 && static_cast<uint64_t>(turnIndexOfPoint.value()) < turns.size()) {
                        (*pointsPerTurn)[static_cast<size_t>(turnIndexOfPoint.value())].push_back(pointIndex);
                    }
                }
            }
            double frameAngle = 0;
            if (toroidalTurns) {
                if (!turn.get_rotation()) {
                    throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Toroidal cores should have rotation in the turn, even if it is 0");
                }
                frameAngle = turn.get_rotation().value() / 180 * std::numbers::pi;
            }
            const double frameCos = std::cos(frameAngle);
            const double frameSin = std::sin(frameAngle);
            auto inTurnFrame = [frameCos, frameSin](ComplexFieldPoint point) {
                const double fieldX = point.get_real();
                const double fieldY = point.get_imaginary();
                point.set_real(fieldX * frameCos + fieldY * frameSin);
                point.set_imaginary(-fieldX * frameSin + fieldY * frameCos);
                return point;
            };
            for (size_t pointIndex : (*pointsPerTurn)[turnIndex]) {
                auto& fieldPoint = fieldPerHarmonic.get_data()[pointIndex];
                // Nearest-crossing classification. The CenterModel emits the secondary
                // sample exactly AT the secondary coordinate, but the WangModel (ABT
                // #227.2 parity) emits a whole surface cluster OFFSET around each
                // crossing, so an exact-match test would file its secondary points under
                // the primary crossing. Comparing the distance to each crossing centre
                // classifies both models' points correctly and is byte-identical for the
                // exact-match case (distance 0 beats anything).
                bool isSecondaryPoint = turnHasSecondCrossing && fieldPoint.get_point().size() >= 2 &&
                    std::hypot(fieldPoint.get_point()[0] - secondaryCoordinates[0],
                               fieldPoint.get_point()[1] - secondaryCoordinates[1]) <
                    std::hypot(fieldPoint.get_point()[0] - turn.get_coordinates()[0],
                               fieldPoint.get_point()[1] - turn.get_coordinates()[1]);
                if (isSecondaryPoint) {
                    secondaryData.push_back(inTurnFrame(fieldPoint));
                    if (quadratureHarmonicData) {
                        secondaryQuadratureData.push_back(inTurnFrame((*quadratureHarmonicData)[pointIndex]));
                    }
                    hasSecondaryCrossing = true;
                }
                else {
                    primaryData.push_back(inTurnFrame(fieldPoint));
                    if (quadratureHarmonicData) {
                        primaryQuadratureData.push_back(inTurnFrame((*quadratureHarmonicData)[pointIndex]));
                    }
                }
            }

            // Built in place: the MAS field classes have no move constructor, so a push_back copies every point.
            auto& primaryComplexField = primaryFields.emplace_back();
            primaryComplexField.get_mutable_data().swap(primaryData);
            primaryComplexField.set_frequency(fieldPerHarmonic.get_frequency());
            if (quadratureHarmonicData) {
                auto& primaryQuadratureComplexField = primaryQuadratureFields.emplace_back();
                primaryQuadratureComplexField.get_mutable_data().swap(primaryQuadratureData);
                primaryQuadratureComplexField.set_frequency(fieldPerHarmonic.get_frequency());
            }

            // Only assembled when this turn can actually have secondary points — the
            // common single-crossing case used to build an empty ComplexField per
            // harmonic for nothing.
            if (turnHasSecondCrossing) {
                auto& secondaryComplexField = secondaryFields.emplace_back();
                secondaryComplexField.get_mutable_data().swap(secondaryData);
                secondaryComplexField.set_frequency(fieldPerHarmonic.get_frequency());
                if (quadratureHarmonicData) {
                    auto& secondaryQuadratureComplexField = secondaryQuadratureFields.emplace_back();
                    secondaryQuadratureComplexField.get_mutable_data().swap(secondaryQuadratureData);
                    secondaryQuadratureComplexField.set_frequency(fieldPerHarmonic.get_frequency());
                }
            }
        }
        std::optional<std::vector<ComplexField>> primaryQuadrature;
        std::optional<std::vector<ComplexField>> secondaryQuadrature;
        if (quadratureFieldPerFrequency) {
            primaryQuadrature = std::move(primaryQuadratureFields);
            secondaryQuadrature = std::move(secondaryQuadratureFields);
        }

        std::optional<double> perpendicularOutlineFactor;
        if (perpendicularOutlineFactorPerTurn) {
            perpendicularOutlineFactor = perpendicularOutlineFactorPerTurn.value()[turnIndex];
        }
        std::optional<double> stackSharingNumber;
        if (stackSharingNumberPerTurn) {
            stackSharingNumber = stackSharingNumberPerTurn.value()[turnIndex];
        }
        auto foundModel = modelPerWinding.find(static_cast<size_t>(windingIndex));
        if (foundModel == modelPerWinding.end()) {
            foundModel = modelPerWinding.emplace(static_cast<size_t>(windingIndex), get_model(wire.get_type(), turnModelOverride)).first;
        }
        const auto& model = foundModel->second;
        std::optional<size_t> flatTurnIndex;
        std::optional<size_t> returnFlatTurnIndex;
        if (parallelCurrentSplit && !parallelCurrentSplit->flatTurnPerTurn.empty()) {
            flatTurnIndex = parallelCurrentSplit->flatTurnPerTurn.at(turnIndex);
        }
        if (parallelCurrentSplit && !parallelCurrentSplit->returnFlatTurnPerTurn.empty()) {
            returnFlatTurnIndex = parallelCurrentSplit->returnFlatTurnPerTurn.at(turnIndex);
        }
        // ABT #2604: a return crossing cut into end pieces from end to end has no field points of its own; it is booked
        // from its pieces all the same. Decided per harmonic from the cut that harmonic was solved on (its band's, ABT
        // #2594): at one band's skin depth the crossing can be pieces from end to end, at another's keep full-thickness
        // cells, which have their samples. A harmonic with no point at a crossing that has full-thickness cells in its cut
        // has lost the samples those cells are booked from.
        if (returnFlatTurnIndex && turnHasSecondCrossing) {
            for (const auto& secondaryField : secondaryFields) {
                const double frequency = secondaryField.get_frequency();
                if (!secondaryField.get_data().empty() || frequency == 0) {
                    continue;  // booked from its samples; at DC the field induces nothing
                }
                const auto& returnScreened = parallelCurrentSplit->flat_turns_at(parallelCurrentSplit->frequency_index(frequency))
                                                 .at(returnFlatTurnIndex.value()).cellScreened;
                if (std::find(returnScreened.begin(), returnScreened.end(), true) != returnScreened.end()) {
                    throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: turn " + turn.get_name() +
                                               " has full-thickness cells at its return crossing at " + std::to_string(frequency) +
                                               " Hz, yet no field point there");
                }
                hasSecondaryCrossing = true;
            }
        }
        if (returnFlatTurnIndex && !hasSecondaryCrossing) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Turn " + turn.get_name() + " has cells at a return crossing it has no field points at");
        }
        // Split the turn's length between its crossings only once both are known: a return crossing booked from its pieces
        // alone (above) takes its half too. Split before that decision, such a crossing was booked over no length and the
        // other crossing over the whole turn, and a harmonic's loss depended on whether another band had field points.
        const double primaryLength = hasSecondaryCrossing ? wireLength / 2 : wireLength;
        const double secondaryLength = hasSecondaryCrossing ? wireLength / 2 : 0;
        if (auto martinezModel = std::dynamic_pointer_cast<WindingProximityEffectLossesMartinezModel>(model)) {
            martinezModel->set_flat_turn(parallelCurrentSplit, flatTurnIndex);
        }
        else if (flatTurnIndex) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Turn " + turn.get_name() + " was resolved into width cells, which only the " +
                                        "Martinez proximity model books, but its winding uses " + model->methodName);
        }
        auto primaryLossesPerHarmonic = calculate_proximity_effect_losses_per_meter(model, wire, temperature, std::move(primaryFields), std::move(primaryQuadrature), perpendicularOutlineFactor, stackSharingNumber).second;
        std::vector<std::pair<double, double>> secondaryLossesPerHarmonic;
        if (hasSecondaryCrossing) {
            // The return crossing is booked from its own cells, when it has them.
            if (auto martinezModel = std::dynamic_pointer_cast<WindingProximityEffectLossesMartinezModel>(model)) {
                martinezModel->set_flat_turn(parallelCurrentSplit, returnFlatTurnIndex);
            }
            secondaryLossesPerHarmonic = calculate_proximity_effect_losses_per_meter(model, wire, temperature, std::move(secondaryFields), std::move(secondaryQuadrature), perpendicularOutlineFactor, stackSharingNumber).second;
            if (secondaryLossesPerHarmonic.size() != primaryLossesPerHarmonic.size()) {
                throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
                    "Primary and secondary crossing harmonics do not match for turn " + std::to_string(turnIndex));
            }
        }

        LossElementPerHarmonic proximityEffectLossesThisTurn;
        proximityEffectLossesThisTurn.set_method_used(model->methodName);
        proximityEffectLossesThisTurn.set_origin(ResultOrigin::SIMULATION);
        proximityEffectLossesThisTurn.get_mutable_harmonic_frequencies().push_back(0);
        proximityEffectLossesThisTurn.get_mutable_losses_per_harmonic().push_back(0);

        for (size_t harmonicIndex = 0; harmonicIndex < primaryLossesPerHarmonic.size(); ++harmonicIndex) {
            auto& primaryThisHarmonic = primaryLossesPerHarmonic[harmonicIndex];
            if (std::isnan(primaryThisHarmonic.first)) {
                throw NaNResultException("NaN found in proximity effect losses");
            }
            double lossThisHarmonic = primaryThisHarmonic.first * primaryLength;
            if (hasSecondaryCrossing) {
                auto& secondaryThisHarmonic = secondaryLossesPerHarmonic[harmonicIndex];
                if (std::isnan(secondaryThisHarmonic.first)) {
                    throw NaNResultException("NaN found in proximity effect losses");
                }
                lossThisHarmonic += secondaryThisHarmonic.first * secondaryLength;
            }

            proximityEffectLossesThisTurn.get_mutable_harmonic_frequencies().push_back(primaryThisHarmonic.second);
            proximityEffectLossesThisTurn.get_mutable_losses_per_harmonic().push_back(lossThisHarmonic);

            totalProximityEffectLosses += lossThisHarmonic;
        }

        windingLossesPerTurn[turnIndex].set_proximity_effect_losses(proximityEffectLossesThisTurn);
    }
    windingLossesOutput.set_winding_losses_per_turn(windingLossesPerTurn);

    windingLossesOutput.set_method_used("AnalyticalModels");
    if (std::isnan(totalProximityEffectLosses)) {
        throw NaNResultException("NaN found in total proximity effect losses");
    }
    windingLossesOutput.set_winding_losses(windingLossesOutput.get_winding_losses() + totalProximityEffectLosses);
    return windingLossesOutput;
}

/**
 * @brief Calculates proximity factor using Rossmanith's model with Bessel functions.
 * 
 * Based on: H. Rossmanith et al., "Measurement and Characterization of High
 * Frequency Losses in Nonideal Litz Wires", IEEE Transactions on Power Electronics,
 * Vol. 26, No. 11, Nov. 2011
 * 
 * This model uses modified Bessel functions of the first kind to calculate the
 * proximity effect factor for round and litz wires. For rectangular conductors,
 * it uses the standard solution from: J. A. Ferreira, "Improved Analytical
 * Modeling of Conductive Losses in Magnetic Components", IEEE TPEL, Vol. 9, No. 1, 1994
 * 
 * For round wires, the proximity factor is:
 * 
 *   G_prox = 2π * α * I₁(α) / I₀(α)
 * 
 * where:
 * - α = (1+j) * r/δ, with r = wire radius, δ = skin depth
 * - I₀, I₁ = modified Bessel functions of the first kind
 * 
 * For rectangular/planar wires:
 *   G_prox = (w·h/δ) * [sinh(w/δ) - sin(w/δ)] / [cosh(w/δ) + cos(w/δ)]
 * 
 * @param wire Wire object containing conductor geometry
 * @param frequency Operating frequency [Hz]
 * @param temperature Operating temperature [K]
 * @return Proximity factor for loss calculation
 */
double WindingProximityEffectLossesRossmanithModel::calculate_proximity_factor(const Wire& wire, double frequency, double temperature) {
    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);
    double factor;
    std::complex<double> alpha(1, 1);

    if (wire.get_type() == WireType::PLANAR || wire.get_type() == WireType::RECTANGULAR || wire.get_type() == WireType::FOIL) {
        double wireWidth = resolve_dimensional_values(wire.get_conducting_width().value());
        double wireHeight = resolve_dimensional_values(wire.get_conducting_height().value());

        if (wire.get_type() == WireType::PLANAR) {
            // PLANAR keeps the legacy form: it is entangled with the C=8 FEM-calibrated width
            // integral in the Wang model and needs the OMFEM planar suite to untangle (ABT #139).
            factor = wireHeight * wireWidth / skinDepth * (sinh(wireWidth / skinDepth) - sin(wireWidth / skinDepth)) / (cosh(wireWidth / skinDepth) + cos(wireWidth / skinDepth));
        }
        else {
            // RECTANGULAR / FOIL. ABT #837, two errors in one expression:
            //  1. height*width is a CROSS-SECTION prefactor; the slab form takes the BREADTH
            //     alone (same defect class as ABT #182 for foil and ABT #832 for rectangular).
            //  2. the kernel was evaluated at width/delta — the WIDE dimension — when the field
            //     penetrates the THIN one. For a 4 x 0.9 mm conductor that is the difference
            //     between G(19) = 1 (saturated) and G(4.3).
            // The June 2026 revert this comment used to cite (de156755) backed out a fix that
            // was itself wrong (it carried a spurious factor 2 and broke PLANAR); the correct
            // slab form has since been FEM-arbitrated twice.
            const double penetrated = std::min(wireHeight, wireWidth) / skinDepth;
            factor = wireWidth / skinDepth * (sinh(penetrated) - sin(penetrated)) / (cosh(penetrated) + cos(penetrated));
        }
    }
    else if (wire.get_type() == WireType::ROUND ) {
        double wireRadius;
        wireRadius = resolve_dimensional_values(wire.get_conducting_diameter().value()) / 2;
        alpha *= wireRadius / skinDepth;
        // Ratio helper has the large-argument asymptotic branch (the raw series
        // silently diverges for |alpha| >~ 20)
        factor = 2 * std::numbers::pi * (alpha * modified_bessel_ratio_I1_I0(alpha)).real();
    }
    else if (wire.get_type() == WireType::LITZ) {
        double wireRadius;
        auto strand = wire.resolve_strand();
        wireRadius = resolve_dimensional_values(strand.get_conducting_diameter()) / 2;
        alpha *= wireRadius / skinDepth;
        factor = 2 * std::numbers::pi * (alpha * modified_bessel_ratio_I1_I0(alpha)).real();
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
    }

    return factor;
}

double WindingProximityEffectLossesRossmanithModel::calculate_turn_losses(const Wire& wire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    double proximityFactor;
    auto optionalproximityFactor = try_get_proximity_factor(wire, frequency, temperature);

    if (optionalproximityFactor) {
        proximityFactor = optionalproximityFactor.value();
    }
    else {
        proximityFactor = calculate_proximity_factor(wire, frequency, temperature);
        set_proximity_factor(wire, frequency, temperature, proximityFactor);
    }

    auto& resistivityModel = get_cached_resistivity_model(); // PERF-003: cached
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);

    // BUG-002 FIX: Use RMS of |H|
    double He2_sum = 0;
    for (auto& datum : data) {
        He2_sum += pow(datum.get_real(), 2) + pow(datum.get_imaginary(), 2);
    }
    double He2_rms = He2_sum / data.size();
    double turnLosses = resistivity * He2_rms * proximityFactor;

    turnLosses *= wire.get_number_conductors().value();

    return turnLosses;
}

/**
 * @brief Calculates proximity effect losses using Wang's 2D field decomposition model.
 * 
 * Based on: Wang et al., "Improved Analytical Model for High-Frequency Winding Losses"
 * and the field decomposition approach for rectangular conductors.
 * 
 * This model decomposes the external magnetic field into components parallel and
 * perpendicular to the conductor faces, computing losses separately for each.
 * 
 * For a rectangular conductor with width c and height h:
 * 
 *   P_prox_x = c*h*ρ/δ * Hx_avg² * [sinh(h/δ) - sin(h/δ)] / [cosh(h/δ) + cos(h/δ)]
 *   P_prox_y = h*c*ρ/δ * Hy_avg² * [sinh(c/δ) - sin(c/δ)] / [cosh(c/δ) + cos(c/δ)]
 * 
 * where:
 * - Hx1, Hx2 = field at bottom and top surfaces (labeled 'bottom', 'top')
 * - Hy1, Hy2 = field at left and right surfaces (labeled 'left', 'right')
 * - Hx_avg = (Hx1 + Hx2) / 2, Hy_avg = (Hy1 + Hy2) / 2
 * 
 * This 2D approach captures the different penetration depths for fields parallel
 * to the short vs long dimension of the conductor.
 * 
 * For field components not aligned with the conductor faces, Ferreira's model
 * is used as a fallback.
 * 
 * @param wire Wire object (rectangular/foil conductor)
 * @param frequency Operating frequency [Hz]
 * @param data Field points at conductor surfaces (labeled top/bottom/left/right)
 * @param temperature Operating temperature [K]
 * @return Proximity effect losses for this turn [W]
 */
double WindingProximityEffectLossesWangModel::calculate_turn_losses(const Wire& wire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    return calculate_turn_losses_impl(wire, frequency, data, nullptr, temperature);
}

double WindingProximityEffectLossesWangModel::calculate_turn_losses_from_phasors(const Wire& wire, double frequency, std::vector<ComplexFieldPoint> inPhaseData, std::vector<ComplexFieldPoint> quadratureData, double temperature) {
    if (inPhaseData.size() != quadratureData.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Wang proximity losses: " + std::to_string(inPhaseData.size()) + " in-phase field points but " +
                                    std::to_string(quadratureData.size()) + " quadrature field points");
    }
    return calculate_turn_losses_impl(wire, frequency, inPhaseData, &quadratureData, temperature);
}

// Every term below is a quadratic form of the field, so the phasor loss adds the in-phase and
// the quadrature forms (|H|^2 = Re^2 + Im^2); the width-sample term bridges the SUMMED low- and
// high-frequency integrals. Without quadrature data every quadrature sum is exactly 0 and the
// result is bit-identical to the single-field model.
double WindingProximityEffectLossesWangModel::calculate_turn_losses_impl(const Wire& wire, double frequency, const std::vector<ComplexFieldPoint>& data, const std::vector<ComplexFieldPoint>* quadratureData, double temperature) {
    auto& resistivityModel = get_cached_resistivity_model(); // PERF-003: cached
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);
    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);
    double c = 0;
    double h = 0;

    if (wire.get_type() == WireType::PLANAR || wire.get_type() == WireType::RECTANGULAR || wire.get_type() == WireType::FOIL) {

        if (!wire.get_conducting_width()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting width in wire");
        }
        if (!wire.get_conducting_height()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting height in wire");
        }
        c = resolve_dimensional_values(wire.get_conducting_width().value());
        h = resolve_dimensional_values(wire.get_conducting_height().value());
    }
    else {
        throw NotImplementedException("Model not implemented for ROUND and LITZ");
    }

    double Hx1 = 0, Hx2 = 0, Hy1 = 0, Hy2 = 0;
    double nonPlanarHe = 0;
    size_t lumpedPointCount = 0;
    std::vector<double> widthSamplesHPerpendicular;
    // Quadrature counterparts (all zero without quadrature data).
    double quadratureHx1 = 0, quadratureHx2 = 0, quadratureHy1 = 0, quadratureHy2 = 0;
    double quadratureNonPlanarHe = 0;
    std::vector<double> quadratureWidthSamplesHPerpendicular;
    if (quadratureData) {
        for (auto& datum : *quadratureData) {
            if (!datum.get_label()) {
                throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing label in induced point");
            }
            else if (datum.get_label().value() == "top") {
                quadratureNonPlanarHe += datum.get_imaginary();
                quadratureHx2 += datum.get_real();
            }
            else if (datum.get_label().value() == "bottom") {
                quadratureNonPlanarHe += datum.get_imaginary();
                quadratureHx1 += datum.get_real();
            }
            else if (datum.get_label().value() == "right") {
                quadratureNonPlanarHe += datum.get_real();
                quadratureHy2 += datum.get_imaginary();
            }
            else if (datum.get_label().value() == "left") {
                quadratureNonPlanarHe += datum.get_real();
                quadratureHy1 += datum.get_imaginary();
            }
            else if (is_width_sample_label(datum.get_label().value())) {
                quadratureWidthSamplesHPerpendicular.push_back(wire.get_type() == WireType::FOIL ? datum.get_real() : datum.get_imaginary());
            }
        }
    }
    for (auto& datum : data) {
        if (!datum.get_label()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing label in induced point");
        }
        else if (datum.get_label().value() == "top") {
            nonPlanarHe += datum.get_imaginary();
            Hx2 += datum.get_real();
            lumpedPointCount++;
        }
        else if (datum.get_label().value() == "bottom") {
            nonPlanarHe += datum.get_imaginary();
            Hx1 += datum.get_real();
            lumpedPointCount++;
        }
        else if (datum.get_label().value() == "right") {
            nonPlanarHe += datum.get_real();
            Hy2 += datum.get_imaginary();
            lumpedPointCount++;
        }
        else if (datum.get_label().value() == "left") {
            nonPlanarHe += datum.get_real();
            Hy1 += datum.get_imaginary();
            lumpedPointCount++;
        }
        else if (is_width_sample_label(datum.get_label().value())) {
            // Width-resolved sample of the total (proximity + gap-fringing,
            // superposed at field level) H component perpendicular to the wide
            // face: y for planar/rectangular, x for foil.
            widthSamplesHPerpendicular.push_back(wire.get_type() == WireType::FOIL ? datum.get_real() : datum.get_imaginary());
        }
    }


    double turnLosses = 0;
    double hTerm = h / skinDepth;
    double cTerm = c / skinDepth;
    if (hTerm > 710) {
        // to avoid cosh overflow according to https://cpp-lang.net/docs/std/math/mathematical_functions/cosh/
        hTerm = 710;
    }
    if (cTerm > 710) {
        // to avoid cosh overflow according to https://cpp-lang.net/docs/std/math/mathematical_functions/cosh/
        cTerm = 710;
    }
    if (wire.get_type() == WireType::FOIL) {
        // FOIL (vertical sheet: thin dimension c across x, breadth h along y).
        // Literature slab form (Dowell 1966 DOI 10.1049/piee.1966.0236; Lammeraner
        // & Stafl 1966; ABT #182 arbitration): per-unit-length proximity of a slab
        // in a tangential field is  P/l = breadth * rho / delta * Ha^2 * G(Delta),
        // G = (sinh - sin)/(cosh + cos), Delta = penetrated thickness / delta.
        // NO cross-section prefactor — the former c*h prefactor under-predicted
        // by 1/c (~2500x at c = 0.4 mm). Field amplitudes are harmonic peaks; with
        // the average-of-both-faces field this reproduces the Dowell m=2 proximity
        // part within 15% (numerically arbitrated against F_R(Delta=1.2, m=2)=1.81).

        // Parallel field: Hy at the left/right faces, penetrating the thickness c.
        turnLosses += h * resistivity / skinDepth * (pow((Hy2 + Hy1) / 2, 2) + pow((quadratureHy2 + quadratureHy1) / 2, 2)) * (sinh(cTerm) - sin(cTerm)) / (cosh(cTerm) + cos(cTerm));

        // Perpendicular field (Hx, normal to the wide face): rotated-slab end
        // term from the top/bottom points — always applied, so losses do not
        // depend on whether width samples are meshed (the integral below only
        // carries the gap-fringing field, which the lumped end points do not
        // see). Mean of squares, not square of the mean — the two foil ends
        // dissipate independently and their Hx carry opposite signs in a
        // symmetric window (a signed average silently cancels them).
        turnLosses += c * resistivity / skinDepth * (pow(Hx1, 2) + pow(Hx2, 2) + pow(quadratureHx1, 2) + pow(quadratureHx2, 2)) / 2 * (sinh(hTerm) - sin(hTerm)) / (cosh(hTerm) + cos(hTerm));
    }
    else if (wire.get_type() == WireType::RECTANGULAR) {
        // RECTANGULAR (wide dimension c across x, thin dimension h along y).
        // Same literature slab form as the FOIL branch (Dowell 1966; Lammeraner &
        // Stafl 1966; ABT #182 arbitration): per-unit-length proximity of a slab in
        // a tangential field is  P/l = breadth * rho / delta * Ha^2 * G(Delta) --
        // NO cross-section prefactor. The former c*h prefactor under-predicted by
        // 1/h resp. 1/c (a 4 x 0.9 mm conductor read ~1000x low: proximity 2e-6 W
        // against 6e-4 W of skin where OMFEM put R_ac/R_dc at 6.0 vs MKF's 2.3 —
        // ABT #832, FEM-arbitrated 2026-08-20).

        // Parallel field (Hx along the wide face, from the top/bottom points),
        // penetrating the thin dimension h.
        turnLosses += c * resistivity / skinDepth * (pow((Hx2 + Hx1) / 2, 2) + pow((quadratureHx2 + quadratureHx1) / 2, 2)) * (sinh(hTerm) - sin(hTerm)) / (cosh(hTerm) + cos(hTerm));
        if (widthSamplesHPerpendicular.empty()) {
            // Perpendicular field (Hy, normal to the wide face): rotated-slab form
            // from the left/right edge points, penetrating the wide dimension c.
            // Mean of squares, not square of the mean — the two edges dissipate
            // independently and their Hy carry opposite signs in a symmetric
            // window (same rule as the FOIL end term).
            turnLosses += h * resistivity / skinDepth * (pow(Hy1, 2) + pow(Hy2, 2) + pow(quadratureHy1, 2) + pow(quadratureHy2, 2)) / 2 * (sinh(cTerm) - sin(cTerm)) / (cosh(cTerm) + cos(cTerm));
        }
    }
    else {
    // Wang 1D slab proximity per turn (PLANAR). NOTE: the c*h
    // prefactor here is dimensionally inconsistent with the slab literature (see
    // the FOIL and RECTANGULAR branches above and ABT #182) but is entangled with the C=8
    // FEM-calibrated width integral below (single-turn planar benchmark, June
    // 2026); correcting it requires re-running the OMFEM planar suite — ABT #139.
    turnLosses += c * h * resistivity / skinDepth * (pow((Hx2 + Hx1) / 2, 2) + pow((quadratureHx2 + quadratureHx1) / 2, 2)) * (sinh(hTerm) - sin(hTerm)) / (cosh(hTerm) + cos(hTerm));
    if (widthSamplesHPerpendicular.empty()) {
        // Legacy lumped path (no width samples meshed, e.g. fringing disabled):
        // perpendicular-field loss from the average of the two edge points.
        turnLosses += h * c * resistivity / skinDepth * (pow((Hy2 + Hy1) / 2, 2) + pow((quadratureHy2 + quadratureHy1) / 2, 2)) * (sinh(cTerm) - sin(cTerm)) / (cosh(cTerm) + cos(cTerm));
    }
    }
    if (!widthSamplesHPerpendicular.empty()) {
        // Width-resolved perpendicular-field eddy loss for a thin flat conductor,
        // replacing the lumped edge-average term. The gap-fringing field varies
        // strongly across a wide trace (Roshen 2007, IEEE TMAG 43(8):3387), so the
        // loss must integrate the superposed total field Hperp(x) along the width.
        // Two exact asymptotes joined by a Padé (harmonic-mean) bridge across the
        // thin-sheet screening transition (delta^2 ~ w*t):
        //  - LF: thin-strip vector-potential integral
        //        P/m = omega^2*t/(2*rho) * integral (A(x)-<A>)^2 dx,  A(x) = -mu0 * integral Hperp dx
        //    (reduces to Roshen Eq. I.3, (pi*mu0*f*Hperp)^2*w^3*t/(6*rho), for uniform Hperp.
        //     Roshen's own skin correction Eq. VIII.1/2 is NOT used: it fails both
        //     limits — it does not tend to 1 at low frequency and gives f^1.5
        //     instead of sqrt(f) at high frequency.)
        //  - HF: skin-limited surface integral P/m = C * rho/delta * integral Hperp(x)^2 dx
        //    with C calibrated against 2D FEM (OMFEM planar-E suite: gaps
        //    0.1/0.5/1/3/10 mm at 20/100/500 kHz; see tests).
        // Field amplitudes are harmonic peaks -> factor 1/2 for time average.
        // C calibrated against 2D FEM (OMFEM, planar E 64/10/50, 1 turn 20x0.209mm,
        // gap y-offset 1.5mm): R_ac/R_dc matches FEM within -8%/+1% at 100/500 kHz
        // and -33% at 20 kHz for the canonical 3 mm gap; sub-mm gaps under-predict
        // 2-3.3x because the analytical fringing field decays faster with distance
        // than the FEM field (image/core-guidance effects) — field-level follow-up.
        // ABT #1188: C IS DERIVED, NOT FITTED (it used to be a bare 8.0 obtained by fitting one
        // planar trace, 20 x 0.209 mm, against one FEM run — and a constant cannot be right,
        // because edge crowding depends on the conductor's ASPECT RATIO).
        //
        // At strong skin effect the conductor EXCLUDES the perpendicular field, so the exterior
        // problem is a perfectly conducting cross-section in a transverse field. Taking that
        // cross-section as the ellipse with the conductor's own semi-axes a = wide/2, b = thin/2
        // (the strip's edge-singularity-free equivalent: a true rectangle's surface current
        // diverges at the corners, an ellipse's does not), the surface field is
        //     H_s(v) = H0 (a + b) |cos v| / sqrt(a^2 sin^2 v + b^2 cos^2 v)
        // — zero at the middle of the wide faces, peaking at the edges with the classical
        // (1 + a/b) enhancement. The loss per unit length is the surface integral
        //     P = 1/2 (rho/delta) * H0^2 (a + b)^2 * INTEGRAL_0^2pi cos^2 v dv / sqrt(...)
        // and dividing by the wide dimension puts it in the same form as the expression below,
        // so C is that integral rather than a number:
        //     C(a, b) = (a + b)^2 / wide * INTEGRAL_0^2pi cos^2 v dv / sqrt(a^2 sin^2 v + b^2 cos^2 v)
        //
        // What it gives: 10.10 for the 20 x 0.209 mm trace C was fitted on (the fit was 8.0, so
        // the derivation reproduces the one case it was tuned to within 26%), 6.04 for a
        // 3.0 x 0.5 mm rectangular wire, 5.82 for 4.0 x 0.9, 11.48 for 20 x 0.1 foil, and 35.94
        // for a 0.1 x 1.6 mm tall strip — a factor of 4.5 above the constant, which is the size
        // of the error a fitted C carries onto a geometry it was never fitted for.
        double wideDimension = (wire.get_type() == WireType::FOIL) ? h : c;
        double thinDimension = (wire.get_type() == WireType::FOIL) ? c : h;
        const double fringingLossCalibration = fringing_edge_crowding_factor(wideDimension, thinDimension);
        size_t numberSamples = widthSamplesHPerpendicular.size();
        double sampleStep = wideDimension / double(numberSamples);
        double vacuumPermeability = Constants().vacuumPermeability;
        double angularFrequency = 2 * std::numbers::pi * frequency;

        // Both integrals are quadratic forms of the profile: evaluate each for the in-phase
        // and (when present) the quadrature profile and add, THEN bridge.
        auto integrateProfile = [&](const std::vector<double>& profile, double& integralSquared, double& integralFluxSquared) {
            std::vector<double> fluxFunction(numberSamples);
            double cumulativeFlux = 0;
            for (size_t sampleIndex = 0; sampleIndex < numberSamples; ++sampleIndex) {
                double HPerpendicular = profile[sampleIndex];
                integralSquared += HPerpendicular * HPerpendicular * sampleStep;
                cumulativeFlux += -vacuumPermeability * HPerpendicular * sampleStep;
                fluxFunction[sampleIndex] = cumulativeFlux;
            }
            double fluxFunctionMean = std::accumulate(fluxFunction.begin(), fluxFunction.end(), 0.0) / double(numberSamples);
            for (size_t sampleIndex = 0; sampleIndex < numberSamples; ++sampleIndex) {
                integralFluxSquared += pow(fluxFunction[sampleIndex] - fluxFunctionMean, 2) * sampleStep;
            }
        };
        double integralHPerpendicularSquared = 0;
        double integralFluxFunctionSquared = 0;
        integrateProfile(widthSamplesHPerpendicular, integralHPerpendicularSquared, integralFluxFunctionSquared);
        if (quadratureData) {
            if (quadratureWidthSamplesHPerpendicular.size() != numberSamples) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "Wang proximity losses: " + std::to_string(numberSamples) + " in-phase width samples but " +
                                            std::to_string(quadratureWidthSamplesHPerpendicular.size()) + " quadrature width samples");
            }
            double quadratureIntegralHPerpendicularSquared = 0;
            double quadratureIntegralFluxFunctionSquared = 0;
            integrateProfile(quadratureWidthSamplesHPerpendicular, quadratureIntegralHPerpendicularSquared, quadratureIntegralFluxFunctionSquared);
            integralHPerpendicularSquared += quadratureIntegralHPerpendicularSquared;
            integralFluxFunctionSquared += quadratureIntegralFluxFunctionSquared;
        }

        double lossLowFrequency = 0.5 * pow(angularFrequency, 2) * thinDimension / (2 * resistivity) * integralFluxFunctionSquared;
        double lossHighFrequency = 0.5 * fringingLossCalibration * resistivity / skinDepth * integralHPerpendicularSquared * perpendicular_high_frequency_factor();
        if (lossLowFrequency > 0 && lossHighFrequency > 0) {
            turnLosses += 1.0 / (1.0 / lossLowFrequency + 1.0 / lossHighFrequency);
        }
    }

    // BUG-003 FIX: Normalize nonPlanarHe by the lumped surface-point count
    // (width samples do not contribute to it and must not dilute the average)
    // FOIL and RECTANGULAR are excluded: their cross components (Hy at the ends,
    // Hx at the faces) are already covered by the parallel/perpendicular slab terms
    // above, so routing them through the Ferreira factor double-counts. FOIL got
    // those two terms in ABT #182; RECTANGULAR got the identical pair in ABT #832,
    // so the same exclusion now applies to it — it was only harmless before because
    // the Ferreira rectangular factor was ~1000x too small (see below) and the term
    // it contributed was indistinguishable from zero. PLANAR still routes through
    // here: its slab branch keeps the legacy c*h prefactor and the C=8 width
    // integral, and untangling that needs the OMFEM planar suite (ABT #139).
    if (wire.get_type() != WireType::FOIL && wire.get_type() != WireType::RECTANGULAR &&
        (nonPlanarHe != 0 || quadratureNonPlanarHe != 0) && lumpedPointCount > 0) {
        nonPlanarHe /= lumpedPointCount;
        quadratureNonPlanarHe /= lumpedPointCount;
        double proximityFactor = WindingProximityEffectLossesFerreiraModel::calculate_proximity_factor(wire, frequency, temperature);
        turnLosses += proximityFactor * (pow(nonPlanarHe, 2) + pow(quadratureNonPlanarHe, 2));
    }

    turnLosses *= wire.get_number_conductors().value();

    return turnLosses;
}

/**
 * @brief Calculates proximity effect factor using Ferreira's analytical method.
 * 
 * Based on: "Improved Analytical Modeling of Conductive Losses in Magnetic Components"
 * by J.A. Ferreira, IEEE Transactions on Power Electronics, Vol. 9, No. 1, January 1994
 * 
 * This implementation uses the orthogonality principle between skin and proximity effects
 * (Appendix A of the paper). The proximity losses per unit length are:
 * 
 *   P_prox = G · H_e²                                           (Eq. A7)
 * 
 * For round conductors, the factor G uses Kelvin functions (ber, bei):
 * 
 *   G = -2πγ · [ber₂(γ)·ber'(γ) + bei₂(γ)·bei'(γ)] / [ber²(γ) + bei²(γ)]   (Eq. A8)
 * 
 * where γ = d/(δ√2), d = wire diameter, δ = skin depth.
 * 
 * For rectangular conductors, the factor uses hyperbolic/trigonometric functions:
 * 
 *   G = (√π/2σ) · ξ · [sinh(ξ) - sin(ξ)] / [cosh(ξ) + cos(ξ)]   (Eq. A9)
 * 
 * where ξ = min(h,w)/δ is the normalized smaller dimension.
 * 
 * @param wire Wire object containing conductor geometry
 * @param frequency Operating frequency [Hz]
 * @param temperature Operating temperature [K]
 * @return Proximity factor G for loss calculation [Ω/m per (A/m)²]
 */
double WindingProximityEffectLossesFerreiraModel::calculate_proximity_factor(const Wire& wire, double frequency, double temperature) {
    double factor;
    auto& resistivityModel = get_cached_resistivity_model(); // PERF-003: cached
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);
    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);

    if (wire.get_type() == WireType::PLANAR || wire.get_type() == WireType::RECTANGULAR || wire.get_type() == WireType::FOIL) {
        if (!wire.get_conducting_width()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting width in wire");
        }
        if (!wire.get_conducting_height()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting height in wire");
        }
        double w = resolve_dimensional_values(wire.get_conducting_width().value());
        double h = resolve_dimensional_values(wire.get_conducting_height().value());

        double xi = std::min(h, w) / skinDepth;
        double slabKernel = (sinh(xi) - sin(xi)) / (cosh(xi) + cos(xi));

        if (wire.get_type() == WireType::PLANAR) {
            // PLANAR keeps the legacy w*xi form. It is dimensionally wrong in the same
            // way as the branch below, but it is entangled with the C=8 FEM-calibrated
            // width integral in the Wang model, and correcting it needs the OMFEM planar
            // suite re-run — ABT #139. Do NOT "fix" this in isolation: the June 2026
            // attempt (de156755) reverted precisely because the planar case blew up.
            factor = w * xi * resistivity * slabKernel;
        }
        else {
            // RECTANGULAR / FOIL. ABT #837: the w*xi form carries a CROSS-SECTION
            // prefactor -- w * (min(h,w)/delta) * rho has units of Ohm*m^2, so multiplied
            // by H^2 [A^2/m^2] it yields W, not the W/m every caller then multiplies by a
            // length. The literature slab form (Dowell 1966; Lammeraner & Stafl 1966; the
            // same arbitration as ABT #182 for foil and ABT #832 for rectangular) is
            //     P/l = breadth * rho/delta * H^2 * G(t/delta)
            // i.e. exactly this expression with 1/delta in place of xi. The difference is
            // a factor min(h,w) -- 0.9 mm on a 4x0.9 mm conductor, so the old factor was
            // ~1100x LOW and the term it produced read as zero.
            factor = w * resistivity / skinDepth * slabKernel;
        }
        if (std::isnan(factor)) {
            throw NaNResultException("NaN found in Ferreira's proximity factor");
        }
    }
    else if (wire.get_type() == WireType::ROUND ||wire.get_type() == WireType::LITZ) {
        double wireDiameter;
        if (wire.get_type() == WireType::ROUND) {
            wireDiameter = resolve_dimensional_values(wire.get_conducting_diameter().value());
        }
        else {
            auto strand = wire.resolve_strand();
            wireDiameter = resolve_dimensional_values(strand.get_conducting_diameter());
        }
        double gamma = wireDiameter / (skinDepth * sqrt(2));
        // ABT #1127: Eq. A8 is a ratio of Kelvin functions, and ber/bei grow like
        // exp(gamma/sqrt(2)) while the power series that evaluates them has terms as
        // large as exp(gamma). Above gamma ~ 20 the ratio is a difference of huge
        // nearly-cancelling numbers and no double-precision series survives it: the
        // proximity factor first overshoots, then crosses ZERO and goes negative
        // (a negative loss), which is what put the vertical notch in the
        // resistance-over-frequency sweep. The strong-skin-effect limit of Eq. A8 is
        // the exact closed form
        //     G -> pi * rho * (sqrt(2) * gamma - 1)
        // which is already within 1.3e-3 of the exact value at gamma = 10, 3e-4 at
        // gamma = 20 and improves as 1/gamma (verified against 60-digit ber/bei).
        // Same treatment, and the same threshold, as modified_bessel_ratio_I1_I0 uses
        // for the Albach skin factor.
        constexpr double gammaAsymptoticThreshold = 20.0;
        if (gamma >= gammaAsymptoticThreshold) {
            factor = std::numbers::pi * resistivity * (sqrt(2) * gamma - 1);
        }
        else {
            // Eq. A8: G = -2*PI*gamma * [...] — the pi was missing, underestimating
            // round/litz proximity losses by exactly pi (numerically verified against
            // the modified-Bessel form 2*pi*rho*Re[alpha*I1(alpha)/I0(alpha)])
            factor = - 2 * std::numbers::pi * gamma * resistivity * (kelvin_function_real(2, gamma) * derivative_kelvin_function_real(0, gamma) + kelvin_function_imaginary(2, gamma) * derivative_kelvin_function_imaginary(0, gamma)) / (pow(kelvin_function_real(0, gamma), 2) + pow(kelvin_function_imaginary(0, gamma), 2));
        }
        if (std::isnan(factor)) {
            throw NaNResultException("NaN found in Ferreira's round/litz proximity factor");
        }


    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
    }

    return factor;
}

double WindingProximityEffectLossesFerreiraModel::calculate_turn_losses(const Wire& wire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    double proximityFactor;
    auto optionalproximityFactor = try_get_proximity_factor(wire, frequency, temperature);

    if (optionalproximityFactor) {
        proximityFactor = optionalproximityFactor.value();
    }
    else {
        proximityFactor = calculate_proximity_factor(wire, frequency, temperature);
        set_proximity_factor(wire, frequency, temperature, proximityFactor);
    }
    // BUG-002 convention (matches every other proximity model): mean of |H|^2
    // over the turn's field points; this model still used the PEAK field point.
    double He2_sum = 0;

    for (auto& datum : data) {
        if (std::isnan(datum.get_real())) {
            throw NaNResultException("NaN found in Ferreira proximity losses calculation");
        }
        if (std::isnan(datum.get_imaginary())) {
            throw NaNResultException("NaN found in Ferreira proximity losses calculation");
        }
        He2_sum += pow(datum.get_real(), 2) + pow(datum.get_imaginary(), 2);
    }
    double He = data.empty() ? 0 : sqrt(He2_sum / data.size());

    double turnLosses = proximityFactor * pow(He, 2);
    turnLosses *= wire.get_number_conductors() ? wire.get_number_conductors().value() : 1;
        if (std::isnan(turnLosses)) {
            throw NaNResultException("NaN found in Ferreira proximity losses calculation: frequency=" + 
                std::to_string(frequency) + ", proximityFactor=" + std::to_string(proximityFactor) + 
                ", He=" + std::to_string(He));
        }

    return turnLosses;
}

/**
 * @brief Calculates proximity effect losses per turn using the Albach model.
 * 
 * Based on: "Induktivitäten in der Leistungselektronik: Spulen, Trafos und ihre 
 * parasitären Eigenschaften" by Manfred Albach
 * Springer Vieweg, 2017, ISBN 978-3-658-15081-5
 * Chapter 4: "Die Verluste in Luftspulen", Section 4.2 "Proximityverluste", pages 79-96
 * 
 * The Albach model calculates proximity losses based on the external magnetic field
 * causing eddy currents in nearby conductors. The model accounts for:
 * - Inhomogeneous external field distribution (Section 4.2.2)
 * - Proximity factor Ds,k for different field harmonics k (Eq. 4.48)
 * - Rückwirkung (reaction) of proximity currents on external field (Section 4.2.3)
 * 
 * Key equations from Chapter 4:
 * 
 * - Eq. (4.32): Proximity losses for homogeneous external field
 *   Pprox = (l/4) * |He|² * Ds
 *   where Ds is the proximity factor based on Bessel functions
 * 
 * - Eq. (4.48): Generalized proximity losses for inhomogeneous field
 *   Pprox = (l/4) * Σ[(|bk+ck|² + |ak-dk|²) * Ds,k]
 *   where ak, bk, ck, dk are Fourier coefficients of surface field
 * 
 * - Skin depth δ from Eq. (1.39):
 *   δ = √(2ρ/(ωμ))  where ρ = resistivity, ω = 2πf
 * 
 * - Complex propagation parameter α from Eq. (4.16):
 *   α = (1+j)/δ
 * 
 * For foil/rectangular conductors, the formula uses tanh for 1D approximation:
 *   Pprox = c * ρ * He² * Re(α*d * tanh(α*d/2))
 *   where c = conductor height, d = conductor width
 * 
 * @param wire Wire object containing conductor geometry
 * @param frequency Operating frequency [Hz]
 * @param data Vector of complex magnetic field points around the conductor
 * @param temperature Operating temperature [K]
 * @return Proximity effect losses for this turn [W]
 */

double WindingProximityEffectLossesAlbachModel::calculate_turn_losses(const Wire& wire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    auto& resistivityModel = get_cached_resistivity_model(); // PERF-003: cached
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);
    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);
    double d = 0;
    double c = 0;

    if (wire.get_type() == WireType::PLANAR || wire.get_type() == WireType::RECTANGULAR || wire.get_type() == WireType::FOIL) {
        if (!wire.get_conducting_width()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting width in wire");
        }
        if (!wire.get_conducting_height()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting height in wire");
        }
        d = resolve_dimensional_values(wire.get_conducting_width().value());
        c = resolve_dimensional_values(wire.get_conducting_height().value());
    }
    else if (wire.get_type() == WireType::LITZ) {
        // Litz wires carry the conductor diameter on the STRAND, not the wire, so
        // wire.get_conducting_diameter() is empty — resolve the strand like the
        // Vandelac/Bartoli models do (was an unguarded .value() → bad_optional_access).
        auto strand = wire.resolve_strand();
        d = resolve_dimensional_values(strand.get_conducting_diameter());
        c = d;
    }
    else {  // ROUND (solid)
        if (!wire.get_conducting_diameter()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting diameter in round wire");
        }
        d = resolve_dimensional_values(wire.get_conducting_diameter().value());
        c = d;
    }
    std::complex<double> alpha(1, 1);
    alpha /= skinDepth;

    // BUG-002 FIX: Use RMS of |H|
    double He2_sum = 0;
    for (auto& datum : data) {
        He2_sum += pow(datum.get_real(), 2) + pow(datum.get_imaginary(), 2);
    }
    double He2_rms = He2_sum / data.size();
    // ABT #837: the leading `c` is a second length that does not belong. Every other model
    // here returns W/m — the aggregator multiplies by the turn length — but c * rho * H^2 *
    // Re[...] has units of W, so this model was under by a factor of one conductor dimension
    // (~1e-3 for a sub-millimetre wire), i.e. it reported essentially zero for every wire
    // type INCLUDING round. Without it the low-frequency limit is rho*d^4/(6*delta^4), which
    // is 1.70x the exact cylinder result pi*rho*d^4/(32*delta^4) — the model's own plate
    // approximation applied to a round wire, and a documented over-estimate rather than a
    // silent zero. (The June 2026 revert cited here backed out a fix that also broke PLANAR
    // for an unrelated reason; see the Rossmanith note above.)
    double turnLosses = resistivity * He2_rms * (alpha * d * tanh(alpha * d / 2.0)).real();

    // Solid round/foil/rect wires carry no explicit number_conductors — default to 1
    // (was an unguarded .value()); litz supplies its strand count.
    turnLosses *= wire.get_number_conductors().value_or(1);

    if (std::isnan(turnLosses)) {
        throw NaNResultException("NaN found in Albach's model for proximity effect losses");
    }

    return turnLosses;
}

/**
 * @brief Calculates proximity factor using Lammeraner's low-frequency approximation.
 * 
 * Based on: "Eddy Currents" by J. Lammeraner and M. Stafl
 * Iliffe Books, London, 1966
 * 
 * Also referenced in: Kutkut 1998, "A Simple Technique to Evaluate Winding Losses
 * Including Two-Dimensional Edge Effects"
 * 
 * Lammeraner's model provides a simplified proximity factor valid for low frequencies
 * where the skin depth is larger than the conductor dimension (d/δ < 1).
 * 
 * The proximity factor scales with the fourth power of the ratio:
 * 
 *   F_prox = 2πρ * (r/2δ)⁴ / 4
 * 
 * where:
 * - r = conducting dimension (radius for round, min dimension for rectangular)
 * - δ = skin depth
 * - ρ = resistivity
 * 
 * The losses are: P_prox = (Hx² + Hy²) * F_prox
 * 
 * This model is computationally efficient but underestimates losses at high frequencies
 * where the skin effect becomes significant.
 * 
 * @param wire Wire object containing conductor geometry
 * @param frequency Operating frequency [Hz]
 * @param temperature Operating temperature [K]
 * @return Proximity factor for loss calculation
 */
double WindingProximityEffectLossesLammeranerModel::calculate_proximity_factor(const Wire& wire, double frequency, double temperature) {
    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);
    double factor;
    double wireConductingDimension;

    if (wire.get_type() == WireType::PLANAR || wire.get_type() == WireType::RECTANGULAR || wire.get_type() == WireType::FOIL) {
        wireConductingDimension = std::min(resolve_dimensional_values(wire.get_conducting_width().value()), resolve_dimensional_values(wire.get_conducting_height().value()));
    }
    else if (wire.get_type() == WireType::ROUND ) {
        wireConductingDimension = resolve_dimensional_values(wire.get_conducting_diameter().value()) / 2;
    }
    else if (wire.get_type() == WireType::LITZ) {
        auto strand = wire.resolve_strand();
        wireConductingDimension = resolve_dimensional_values(strand.get_conducting_diameter()) / 2;
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
    }

    auto& resistivityModel = get_cached_resistivity_model(); // PERF-003: cached
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);

    // CRITICAL FIX: Lammeraner's formula is only valid for low frequencies where d/δ < 1
    // (Lammeraner & Stafl, 1966; Kutkut 1998). At high frequencies where skin depth is 
    // much smaller than conductor dimension, this formula overestimates losses by (d/δ)^4.
    // For rectangular wires at 1MHz with d=0.9mm and δ=66μm, d/δ=13.6, leading to
    // errors of ~34,000x (19,833,400% error observed in testing).
    double normalizedDimension = wireConductingDimension / skinDepth;
    
    if (normalizedDimension > 1.0) {
        // Model not valid at this frequency - d/δ must be < 1 for Lammeraner approximation
        throw InvalidInputException(ErrorCode::INVALID_INPUT, 
            "Lammeraner proximity model is only valid for low frequencies where conductor_dimension/skin_depth < 1. "
            "Current ratio is " + std::to_string(normalizedDimension) + 
            ". Use a different proximity model (e.g., WANG or FERREIRA) for high frequencies.");
    }

    // ABT #837: wireConductingDimension is ALREADY the half-dimension for round/litz (the
    // radius, set above as diameter/2), so dividing by 2 again here halved it twice and the
    // fourth power turned that into a factor 1/16 — the model read 16x LOW everywhere inside
    // its own validity window. With the stray /2 gone this is
    //     2*pi*rho*(r/delta)^4/4 = pi*rho*d^4/(32*delta^4)
    // which is EXACTLY the low-frequency limit of the Kelvin-function proximity factor that
    // Ferreira/Rossmanith evaluate (verified against an independent radial-mode solve).
    factor = 2.0 * std::numbers::pi * resistivity * pow(wireConductingDimension / skinDepth, 4) / 4;

    return factor;
}


// ============================================================================================
// MARTINEZ MODEL (ABT #1188) — proximity loss with field exclusion. See the header for the
// derivation; the short version is that a conductor thicker than a skin depth excludes the
// field rather than letting it through, and the loss is then a surface integral over the
// excluded (edge-crowded) field instead of a volume integral over a field that is not there.
// ============================================================================================


// ============================================================================================
// EWALD & BIELA (EPE'23) — the published analytical 2D model for rectangular conductors.
// Implemented from the paper's equation (7), external term only (the internal term is the inner
// skin effect, which MKF accounts for in WindingSkinEffectLosses).
// ============================================================================================
double WindingProximityEffectLossesEwaldModel::calculate_turn_losses(const Wire& wire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    if (data.empty()) {
        return 0;
    }
    if (wire.get_type() != WireType::RECTANGULAR && wire.get_type() != WireType::PLANAR &&
        wire.get_type() != WireType::FOIL) {
        throw ModelNotAvailableException(
            "The Ewald model is derived for conductors of rectangular cross-section only.");
    }
    auto& resistivityModel = get_cached_resistivity_model();
    const double resistivity = resistivityModel->get_resistivity(wire.resolve_material(), temperature);
    const double skinDepth = sqrt(resistivity / (std::numbers::pi * frequency * Constants().vacuumPermeability));
    if (!(skinDepth > 0)) {
        return 0;
    }
    // The paper's w is the conductor width (x) and h its height (y), figure 3.
    const double width = wire.get_maximum_conducting_width();
    const double height = wire.get_maximum_conducting_height();
    if (!(width > 0) || !(height > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
            "The Ewald model needs both conducting dimensions of the rectangular wire");
    }

    // Mean external field on the conductor, by component. get_real() is Hx, get_imaginary() is Hy.
    // Width samples are skipped: this model takes ONE homogeneous field per surface by
    // construction (section II-C), which is exactly the assumption under test.
    double sumFieldX = 0;
    double sumFieldY = 0;
    size_t count = 0;
    for (const auto& point : data) {
        if (point.get_label() && is_width_sample_label(point.get_label().value())) {
            continue;
        }
        sumFieldX += point.get_real();
        sumFieldY += point.get_imaginary();
        ++count;
    }
    if (count == 0) {
        return 0;
    }
    const double fieldX = sumFieldX / double(count);
    const double fieldY = sumFieldY / double(count);

    const std::complex<double> gamma = std::complex<double>(1.0, 1.0) / skinDepth;
    const std::complex<double> psiX = gamma * width * std::tanh(gamma * height / 2.0);
    const std::complex<double> psiY = gamma * height * std::tanh(gamma * width / 2.0);
    // Equation (7), external term. MKF's field points are PEAK harmonic amplitudes and its other
    // models take the 1/2 for the time average explicitly; the paper's (7) already carries the
    // 1/2 of Poynting's theorem (its low-frequency limit (8) reproduces the classical result for
    // peak amplitudes without a further factor), so none is applied here.
    const double losses = resistivity * std::real(psiX * fieldX * fieldX + psiY * fieldY * fieldY);
    return std::max(0.0, losses);
}

double WindingProximityEffectLossesMartinezModel::calculate_exclusion_factor(double wideDimension, double thinDimension, bool fieldAlongWide) {
    return stadium_exclusion_factor(wideDimension, thinDimension, fieldAlongWide);
}

double WindingProximityEffectLossesMartinezModel::calculate_edge_crowding_factor(double wideDimension, double thinDimension) {
    return calculate_exclusion_factor(wideDimension, thinDimension, false);
}



double WindingProximityEffectLossesMartinezModel::calculate_flat_cell_end_term(double thicknessInSkinDepths) {
    if (!(thicknessInSkinDepths >= 0) || !std::isfinite(thicknessInSkinDepths)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the end term needs a finite, non-negative thickness in skin depths, got " +
                                    std::to_string(thicknessInSkinDepths));
    }
    // E(nu), nu = t / delta: the finite-difference solve of scripts/flat_cell_end_term.py (two strip widths agree within
    // 1 % at nu = 8, the mesh refinement within 3 %). Below nu = 0.5 the end adds nothing the flat faces do not already carry.
    static const std::array<std::pair<double, double>, 15> table{{
        {0.5, 0.0}, {1.0, 0.004}, {1.5, 0.056}, {1.75, 0.132}, {2.0, 0.261}, {2.25, 0.409}, {2.5, 0.577}, {2.75, 0.734},
        {3.0, 0.869}, {3.5, 1.057}, {4.0, 1.168}, {5.0, 1.283}, {6.0, 1.351}, {8.0, 1.444}, {10.0, 1.500}}};
    if (thicknessInSkinDepths <= table.front().first) {
        return 0;
    }
    if (thicknessInSkinDepths > table.back().first) {
        // The perfect-conductor limit 2.728 and the delta^(1/3) series of the right-angle corner (fitted to the table's
        // tail; it reproduces nu = 5 within 1 %).
        const double inverseCubeRoot = std::cbrt(1.0 / thicknessInSkinDepths);
        return 2.728 - 3.413 * inverseCubeRoot + 1.655 * inverseCubeRoot * inverseCubeRoot;
    }
    for (size_t i = 1; i < table.size(); ++i) {
        if (thicknessInSkinDepths <= table[i].first) {
            const double fraction = (thicknessInSkinDepths - table[i - 1].first) / (table[i].first - table[i - 1].first);
            return table[i - 1].second + fraction * (table[i].second - table[i - 1].second);
        }
    }
    throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: the end-term table lookup fell through");
}

// A flat turn resolved into width cells (FlatTurnCells). Each cell is a slab of the conductor's thickness with the field
// H along its faces from everything outside its own slab (the "cellsample" point at its centre) and the sheet current
// K = J / w its own cell current gives it. The faces then carry H + K/2 and H - K/2, and the exact slab solution books
//     w [2 |H|^2 (F - 2G) + |K|^2 (F/2 + G)] / (2 sigma delta)
//     F = (sinh 2nu + sin 2nu) / (cosh 2nu - cos 2nu),  G = (sinh nu cos nu + cosh nu sin nu) / (cosh 2nu - cos 2nu)
// with no cross term, so the phase convention of K against H does not enter.
// ABT #2384 (Alf 2026-11-20, "find a converging kernel"): the faces carry +-K/2 only where the current is uniform across the
// width, so that its field wraps from one face to the other. A sheet current K(x) makes the face-field jump
// Kj(x) = (K * P)(x), P(u) = (h / pi) / (u^2 + h^2), h = t / 2 (each line current's tangential field at the faces): K for a
// uniform sheet, far less for the peak a perpendicular field drives within a skin depth of the conductor's end, whose field
// closes round the end and which flows through the whole thickness. So the cell books its jump Kj as the slab's net current
// and the rest of its current uniform through the thickness (the cross term vanishes: the slab profile's mean is 1 / t):
//     w [2 |H|^2 (F - 2G) + |Kj|^2 (F/2 + G) + (|K|^2 - |Kj|^2) / nu] / (2 sigma delta),
// Kj the cell's mean of K * P over this conductor's cells, its weights normalised to 1 (a uniform K gives Kj = K and the
// expression above). With |K|^2 (F/2 + G) instead, cells narrower than the thickness booked the end peak as face-crowded:
// on the multi-window E 42 primary (0.8 mm bars, 100 kHz) the loss grew without bound as the cells shrank (0.71x 2-D OMFEM
// at one-thickness cells, 1.72x at an eighth); with Kj it converges, 0.93-1.11x per turn, and OMFEM's own current per cell
// matches the cells' within 5-10 %. Each end cell adds the end face and its
// corners, E(nu) t 2|H|^2 / (2 sigma delta). The skin model books the turn's current spread uniformly over its width,
// W |I / W|^2 (F/2 + G) / (2 sigma delta), so that is taken off: what remains is the proximity loss -- the field terms
// and the redistribution of the current across the width. A uniform sheet minimises the K term at a given current, so
// the remainder cannot be negative.
double WindingProximityEffectLossesMartinezModel::calculate_flat_cell_losses(double frequency, double resistivity, const std::vector<ComplexFieldPoint>& data, const std::vector<ComplexFieldPoint>* quadratureData) const {
    if (!_parallelCurrentSplit || !_flatTurnIndex) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the turn has no resolved cells");
    }
    if (frequency == 0) {
        // No eddy currents at DC: the field induces nothing and the current is uniform.
        return 0;
    }
    const size_t frequencyIndex = _parallelCurrentSplit->frequency_index(frequency);
    // The cells this harmonic was solved on (its band's cut, ABT #2594).
    const auto& flat = _parallelCurrentSplit->flat_turns_at(frequencyIndex).at(_flatTurnIndex.value());
    const auto& cellCurrents = _parallelCurrentSplit->cellCurrentPerFrequency.at(frequencyIndex).at(_flatTurnIndex.value());
    const size_t numberCells = flat.cellWidths.size();
    if (cellCurrents.size() != numberCells) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: " + std::to_string(cellCurrents.size()) + " cell currents for " +
                                    std::to_string(numberCells) + " cells");
    }
    if (quadratureData && quadratureData->size() != data.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the quadrature field has " + std::to_string(quadratureData->size()) +
                                    " points where the in-phase field has " + std::to_string(data.size()));
    }

    // The field along the faces at each full-thickness cell: the mean of its two face samples (see the field step), in
    // cell order; an end piece has none (it is booked from its own current).
    std::vector<double> parallelFieldSquared(numberCells, 0.0);
    std::vector<size_t> samplePoints;
    for (size_t pointIndex = 0; pointIndex < data.size(); ++pointIndex) {
        if (data[pointIndex].get_label() && data[pointIndex].get_label().value() == "cellsample") {
            samplePoints.push_back(pointIndex);
        }
    }
    if (flat.cellScreened.size() != numberCells) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: " + std::to_string(flat.cellScreened.size()) + " screening flags for " +
                                    std::to_string(numberCells) + " cells");
    }
    const size_t screenedCells = static_cast<size_t>(std::count(flat.cellScreened.begin(), flat.cellScreened.end(), true));
    if (samplePoints.size() != 2 * screenedCells) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: " + std::to_string(samplePoints.size()) + " cell samples for " +
                                    std::to_string(screenedCells) + " full-thickness cells (two each)");
    }
    size_t nextSample = 0;
    for (size_t cellIndex = 0; cellIndex < numberCells; ++cellIndex) {
        if (!flat.cellScreened[cellIndex]) {
            continue;
        }
        double inPhase = 0;
        double quadrature = 0;
        for (size_t side = 0; side < 2; ++side, ++nextSample) {
            const size_t pointIndex = samplePoints[nextSample];
            const auto& point = data[pointIndex];
            const double along = flat.along(point.get_point()[0], point.get_point()[1]);
            if (std::abs(along - flat.cellCentres[cellIndex]) > 1e-9 * flat.width) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: cell sample " + std::to_string(nextSample) + " is not at its cell");
            }
            // get_real() is Hx, get_imaginary() is Hy.
            inPhase += (flat.wideAlongX ? point.get_real() : point.get_imaginary()) / 2;
            if (quadratureData) {
                const auto& quadraturePoint = (*quadratureData)[pointIndex];
                quadrature += (flat.wideAlongX ? quadraturePoint.get_real() : quadraturePoint.get_imaginary()) / 2;
            }
        }
        parallelFieldSquared[cellIndex] = inPhase * inPhase + quadrature * quadrature;
    }

    const double skinDepth = std::sqrt(resistivity / (std::numbers::pi * frequency * Constants().vacuumPermeability));
    // The slab functions of a thickness (a cell of a rounded end is thinner than the conductor).
    const auto slab_functions = [skinDepth](double thickness) {
        const double nu = thickness / skinDepth;
        if (nu > 300) {
            // cosh 2nu overflows beyond nu ~ 355; the ratios are 1 and 0 to double precision long before.
            return std::pair<double, double>{1.0, 0.0};
        }
        const double denominator = std::cosh(2 * nu) - std::cos(2 * nu);
        return std::pair<double, double>{(std::sinh(2 * nu) + std::sin(2 * nu)) / denominator, (std::sinh(nu) * std::cos(nu) + std::cosh(nu) * std::sin(nu)) / denominator};
    };
    const auto [functionF, functionG] = slab_functions(flat.thickness);
    const double surfaceResistanceOverTwo = resistivity / skinDepth / 2;  // 1 / (2 sigma delta)
    // Per metre of the turn (the caller multiplies by its length): each cell over its own length, as a share of the turn's
    // (FlatTurnCells::cellLengthRatios), and the uniform sheet the skin step books over the conductor's own length
    // (conductorLengthRatio). That sheet is the least the cells can carry: sum_e w_e (L_e / L_t) |K_e|^2 is least for the
    // DC split K_e ~ 1 / L_e, |I|^2 / sum_e (w_e L_t / L_e) = (L_c / L_t) |I|^2 / W, L_c the conductor's length, since the
    // cells' lengths combine as their conductances do. So the remainder is never below 0.
    if (flat.cellLengthRatios.size() != numberCells || !(flat.conductorLengthRatio > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: " + std::to_string(flat.cellLengthRatios.size()) + " cell lengths for " +
                                    std::to_string(numberCells) + " cells, conductor length ratio " + std::to_string(flat.conductorLengthRatio));
    }
    if (flat.cellHeights.size() != numberCells || flat.cellScreened.size() != numberCells) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: " + std::to_string(flat.cellHeights.size()) + " cell heights and " +
                                    std::to_string(flat.cellScreened.size()) + " screening flags for " + std::to_string(numberCells) + " cells");
    }
    double losses = 0;
    std::complex<double> turnCurrent = 0;
    for (size_t cellIndex = 0; cellIndex < numberCells; ++cellIndex) {
        const double cellWidth = flat.cellWidths[cellIndex];
        turnCurrent += cellCurrents[cellIndex];
        if (flat.cellScreened[cellIndex]) {
            // A full-thickness cell: the slab with H along its faces and its own sheet current K.
            const double sheetCurrentSquared = std::norm(cellCurrents[cellIndex] / cellWidth);
            const auto [cellF, cellG] = slab_functions(flat.cellHeights[cellIndex]);
            losses += flat.cellLengthRatios[cellIndex] * cellWidth * (2 * parallelFieldSquared[cellIndex] * (cellF - 2 * cellG) + sheetCurrentSquared * (cellF / 2 + cellG));
        }
        else {
            // An end piece, no wider and (at the faces) no taller than half a skin depth: its current flows uniformly
            // through it, |I|^2 / (2 sigma w h), here over the common factor 1 / (2 sigma delta).
            losses += flat.cellLengthRatios[cellIndex] * std::norm(cellCurrents[cellIndex]) * skinDepth / (cellWidth * flat.cellHeights[cellIndex]);
        }
    }
    if (!(losses >= 0) || !std::isfinite(losses)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: the cells book a loss of " + std::to_string(losses * surfaceResistanceOverTwo) + " W/m");
    }
    // The skin step books the turn's current spread uniformly over its two wide faces (a 1-D sheet, FERREIRA), so that is
    // taken off: what remains is the proximity loss. It can be negative (Alf 2026-11-24): where the field is weak, as on
    // the outer bars of a stack, the current also runs down the end faces, over a perimeter of 2 (W + t) instead of 2 W, and
    // the turn's whole loss falls below the 1-D sheet (2-D OMFEM, ETD 49 stack, outer bar at 500 kHz: R_ac/R_dc 5.12 against
    // the sheet's 5.37). The total stays the turn's loss; the sheet over-states its skin share, and this term corrects it.
    // The skin step books that sheet on the wire's real section (WindingOhmicLosses' DC loss times FERREIRA's factor of the
    // thickness), so the sheet taken off is as wide as the cells' area over the thickness, not the sharp rectangle's width:
    // at DC the cells share the current by their area and carry exactly |I|^2 / (2 sigma A), and the sheet then matches it.
    // With the full width, a rounded wire kept (W t / A - 1) of its sheet loss as proximity at every frequency: 2.7 % of DC
    // on a 7.10 x 4.50 mm wire with 1 mm edges, R_ac/R_dc 1.044 at 60 Hz against 2-D OMFEM's 1.017 (ABT #2594).
    if (!(flat.cellArea > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the turn's cells have no area");
    }
    const double uniformSheet = flat.conductorLengthRatio * std::norm(turnCurrent) * flat.thickness / flat.cellArea;
    losses -= uniformSheet * (functionF / 2 + functionG);
    losses *= surfaceResistanceOverTwo;
    return losses;
}

double WindingProximityEffectLossesMartinezModel::calculate_turn_losses(const Wire& wire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    return calculate_turn_losses_impl(wire, frequency, data, nullptr, temperature);
}

double WindingProximityEffectLossesMartinezModel::calculate_turn_losses_from_phasors(const Wire& wire, double frequency, std::vector<ComplexFieldPoint> inPhaseData, std::vector<ComplexFieldPoint> quadratureData, double temperature) {
    if (inPhaseData.size() != quadratureData.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Martinez proximity losses: " + std::to_string(inPhaseData.size()) + " in-phase field points but " +
                                    std::to_string(quadratureData.size()) + " quadrature field points");
    }
    return calculate_turn_losses_impl(wire, frequency, inPhaseData, &quadratureData, temperature);
}

// Phasor field: every squared-field sum takes the in-phase plus the quadrature component
// (|H|^2 = Re^2 + Im^2), and each low/high-frequency bridge acts on the SUMMED forms. Without
// quadrature data every quadrature sum is exactly 0: bit-identical to the single-field model.
double WindingProximityEffectLossesMartinezModel::calculate_turn_losses_impl(const Wire& wire, double frequency, const std::vector<ComplexFieldPoint>& data, const std::vector<ComplexFieldPoint>* quadratureData, double temperature) {
    // ABT #2604: a turn resolved into width cells is booked from its cells even with no field point: a strip cut into end
    // pieces from end to end has no samples (its pieces are booked from their own split currents), and returning 0 for it
    // dropped its whole proximity loss.
    if (data.empty() && !_flatTurnIndex) {
        return 0;
    }
    auto& resistivityModel = get_cached_resistivity_model();
    const double resistivity = resistivityModel->get_resistivity(wire.resolve_material(), temperature);
    const double skinDepth = sqrt(resistivity / (std::numbers::pi * frequency * Constants().vacuumPermeability));
    if (!(skinDepth > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Martinez model: non-positive skin depth at " + std::to_string(frequency) + " Hz");
    }
    if (_flatTurnIndex) {
        return calculate_flat_cell_losses(frequency, resistivity, data, quadratureData);
    }
    for (const auto& point : data) {
        if (point.get_label() && point.get_label().value() == "cellsample") {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Martinez proximity losses: width-cell samples on a turn that was not resolved into width cells");
        }
    }

    // RECTANGULAR-SECTION WIRES ONLY (Alf, 2026-09-19). A round conductor is not this model's
    // to claim: Ferreira 1994 is the EXACT Bessel solution for an isolated cylinder in a
    // transverse AC field, so it already carries the field exclusion this model derives and it
    // is exact at every frequency rather than bridged between two asymptotes. Round and litz
    // wire keep Ferreira; sending them here would be a step backwards, so it throws instead of
    // silently giving a worse answer.
    if (wire.get_type() != WireType::RECTANGULAR && wire.get_type() != WireType::PLANAR &&
        wire.get_type() != WireType::FOIL) {
        throw ModelNotAvailableException(
            "The Martinez proximity model is for rectangular-section wires (rectangular, planar, "
            "foil); round and litz conductors are served exactly by Ferreira's Bessel solution.");
    }

    double wideDimension;
    double thinDimension;
    if (wire.get_type() == WireType::FOIL) {
        wideDimension = wire.get_maximum_conducting_height();
        thinDimension = wire.get_maximum_conducting_width();
    }
    else {
        wideDimension = wire.get_maximum_conducting_width();
        thinDimension = wire.get_maximum_conducting_height();
    }
    if (!(wideDimension > 0) || !(thinDimension > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
            "Martinez model: the wire carries no usable conducting dimensions");
    }

    // DECOMPOSE THE FIELD. This is the heart of the model and the thing a magnitude-only
    // treatment gets wrong: the two field components are excluded by the conductor in completely
    // different geometries.
    //
    //   PARALLEL to the wide face (Hx on a rectangular wire): the field runs along the face. It
    //   is not excluded sideways and there is no edge crowding — the conductor simply presents
    //   two wide faces to it, each dissipating the surface-resistance loss 1/2 (rho/delta) H^2.
    //   Two faces, so the coefficient is 2, and it is geometry-independent.
    //
    //   PERPENDICULAR to the wide face (Hy): the field is driven INTO the face and the conductor
    //   excludes it, so the induced surface current has to run round the section and crowds at
    //   the edges. That is where the ellipse solution and its aspect-ratio factor belong.
    //
    // In a winding window the parallel component usually dominates; near a gap the perpendicular
    // one does. Charging the perpendicular treatment to the total magnitude over-predicts the
    // ordinary window field by the ratio of the two coefficients — measured at 2.6x on the
    // ABT #832 rectangular fixtures before this decomposition was put in.
    const bool wideAlongY = (wire.get_type() == WireType::FOIL);
    std::vector<double> perpendicularProfile;
    // SIGNED sums, not sums of squares (ABT #1274). Skin and proximity losses are orthogonal
    // (Ferreira): the proximity field a conductor sees is the AVERAGE of the fields on its two
    // opposite faces, and the DIFFERENCE between them is the conductor's own current, I/w, which
    // the skin-effect model already charges. A mean of squares is H_avg^2 + (dH/2)^2 and so
    // counts the own-current field twice -- about 1% on a 16-layer stack, but the WHOLE loss on
    // a single-layer winding, where H_avg = 0 and only the own field remains.
    double parallelFieldSum = 0;
    size_t parallelCount = 0;
    double edgeFieldSum = 0;
    size_t edgeCount = 0;
    std::vector<double> quadraturePerpendicularProfile;
    // Width-resolved PARALLEL field (ABT #1304), read off "fullwidthsample" points: the field along the wide face
    // varies across the width (near the window walls, a gap, the stack ends) and the loss goes with its SQUARE, so
    // the mid-width value squared under-counts every non-uniform profile. Each strip of the face is the 1-D slab
    // problem in its own local field, so the exact slab kernel applies strip by strip.
    std::vector<double> parallelProfile;
    std::vector<double> quadratureParallelProfile;
    double quadratureParallelFieldSum = 0;
    double quadratureEdgeFieldSum = 0;
    if (quadratureData) {
        // Signed sums, as in phase (the counts come from the in-phase pass over the same points).
        for (const auto& point : *quadratureData) {
            if (!point.get_label()) {
                continue;
            }
            const auto label = point.get_label().value();
            const double fieldX = point.get_real();
            const double fieldY = point.get_imaginary();
            if (is_width_sample_label(label)) {
                quadraturePerpendicularProfile.push_back(wideAlongY ? fieldX : fieldY);
                if (label == "fullwidthsample") {
                    quadratureParallelProfile.push_back(wideAlongY ? fieldY : fieldX);
                }
            }
            else if (label == "top" || label == "bottom") {
                quadratureParallelFieldSum += (wideAlongY ? fieldY : fieldX);
            }
            else if (label == "left" || label == "right") {
                if (wideAlongY) {
                    quadratureParallelFieldSum += fieldY;
                }
                else {
                    quadratureEdgeFieldSum += fieldY;
                }
            }
        }
    }
    for (const auto& point : data) {
        if (!point.get_label()) {
            continue;
        }
        const auto label = point.get_label().value();
        // get_real() is Hx and get_imaginary() is Hy: these are field components, not a phasor.
        const double fieldX = point.get_real();
        const double fieldY = point.get_imaginary();
        if (is_width_sample_label(label)) {
            perpendicularProfile.push_back(wideAlongY ? fieldX : fieldY);
            if (label == "fullwidthsample") {
                parallelProfile.push_back(wideAlongY ? fieldY : fieldX);
            }
        }
        else if (label == "top" || label == "bottom") {
            // The wide faces of a rectangular wire; the flat faces of a foil are left/right.
            parallelFieldSum += (wideAlongY ? fieldY : fieldX);
            ++parallelCount;
        }
        else if (label == "left" || label == "right") {
            if (wideAlongY) {
                // A foil's wide faces ARE left/right, so these carry its parallel field.
                parallelFieldSum += fieldY;
                ++parallelCount;
            }
            else {
                // The short ends of a rectangular wire. They carry the PERPENDICULAR component,
                // and they are the only source of it when no width samples were meshed (fringing
                // disabled). Dropping them made the model return exactly zero for a field normal
                // to the wide face — caught against Ewald & Biela's benchmark, where a purely
                // perpendicular 250 A/m field gave 0 W/m.
                edgeFieldSum += fieldY;
                ++edgeCount;
            }
        }
    }

    // INTEGRAL Hperp^2 dx along the wide face, resolved where width samples exist.
    double integralPerpendicularSquared = 0;
    std::vector<double> profile = perpendicularProfile;
    if (profile.empty() && edgeCount > 0) {
        // No width-resolved samples: take the perpendicular field as uniform across the face, at
        // the level the short ends report: the magnitude of the mean phasor (in phase and in quadrature).
        const double meanEdgeInPhase = edgeFieldSum / double(edgeCount);
        const double meanEdgeQuadrature = quadratureEdgeFieldSum / double(edgeCount);
        profile.assign(8, hypot(meanEdgeInPhase, meanEdgeQuadrature));
        quadraturePerpendicularProfile.clear();
    }
    if (!quadraturePerpendicularProfile.empty() && quadraturePerpendicularProfile.size() != profile.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Martinez proximity losses: " + std::to_string(profile.size()) + " in-phase width samples but " +
                                    std::to_string(quadraturePerpendicularProfile.size()) + " quadrature width samples");
    }
    if (!profile.empty()) {
        const double sampleStep = wideDimension / double(profile.size());
        for (double fieldValue : profile) {
            integralPerpendicularSquared += fieldValue * fieldValue * sampleStep;
        }
        for (double fieldValue : quadraturePerpendicularProfile) {
            integralPerpendicularSquared += fieldValue * fieldValue * sampleStep;
        }
    }

    // EACH COMPONENT GETS ITS OWN LOW/HIGH-FREQUENCY BRIDGE, and the two are summed. Bridging the
    // COMBINED loss is wrong: a turn in a purely parallel field has no perpendicular asymptote at
    // all, and a single bridge then collapses the whole result to zero. (Both zero cases showed up
    // on Ewald & Biela's benchmark — first perpendicular, then parallel after a partial fix.)
    const double surfaceResistance = resistivity / skinDepth;
    const double angularFrequency = 2 * std::numbers::pi * frequency;
    const double vacuumPermeability = Constants().vacuumPermeability;
    double meanParallelSquared = parallelCount > 0 ? pow(parallelFieldSum / double(parallelCount), 2) + pow(quadratureParallelFieldSum / double(parallelCount), 2) : 0.0;
    if (!parallelProfile.empty()) {
        if (!quadratureParallelProfile.empty() && quadratureParallelProfile.size() != parallelProfile.size()) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Martinez proximity losses: " + std::to_string(parallelProfile.size()) +
                                        " in-phase full width samples but " + std::to_string(quadratureParallelProfile.size()) + " quadrature ones");
        }
        double sumSquares = 0;
        for (double fieldValue : parallelProfile) {
            sumSquares += fieldValue * fieldValue;
        }
        for (double fieldValue : quadratureParallelProfile) {
            sumSquares += fieldValue * fieldValue;
        }
        meanParallelSquared = sumSquares / double(parallelProfile.size());
    }

    // THE FLAT FACES HAVE AN EXACT SOLUTION, SO THEY GET IT (ABT #1274). A field along the wide
    // face diffuses through the thin dimension, which is the 1D slab problem and is solved in
    // closed form at every frequency:
    //     P/l = length * (rho/delta) * H^2 * (sinh x - sin x) / (cosh x + cos x),   x = t/delta
    // with the right limits by construction (sigma w^2 mu0^2 H^2 t^3 / 24 below, two faces of
    // surface loss above). The harmonic-mean bridge this replaces reads 11% low at t/delta = 1 and
    // 27% low at 1.73 against that exact form -- which is the droop the model showed against 2D
    // OMFEM on a planar stack (0.83 -> 0.66 from 50 to 300 kHz).
    // Only the two END CAPS of the stadium still need a bridge: they are what the exclusion
    // factor adds over two flat faces, C*w - 2*(w - t), and at low frequency they are one
    // cylinder of diameter t, pi w^2 mu0^2 H^2 t^4 / (128 rho).
    const double parallelExclusionFactor = calculate_exclusion_factor(wideDimension, thinDimension, true);
    const double flatLength = std::max(0.0, wideDimension - thinDimension);
    const double thicknessInSkinDepths = thinDimension / skinDepth;
    const double slabKernel = thicknessInSkinDepths > 50
        ? 1.0
        : (sinh(thicknessInSkinDepths) - sin(thicknessInSkinDepths)) /
          (cosh(thicknessInSkinDepths) + cos(thicknessInSkinDepths));
    const double lossParallelFlat = flatLength * surfaceResistance * meanParallelSquared * slabKernel;
    const double highFrequencyCaps = 0.5 * surfaceResistance * meanParallelSquared *
                                     std::max(0.0, parallelExclusionFactor * wideDimension - 2 * flatLength);
    const double lowFrequencyCaps = std::numbers::pi * pow(angularFrequency, 2) * pow(vacuumPermeability, 2) *
                                    meanParallelSquared * pow(thinDimension, 4) / (128 * resistivity);
    double lossParallel = lossParallelFlat;
    if (lowFrequencyCaps > 0 && highFrequencyCaps > 0) {
        lossParallel += 1.0 / (1.0 / lowFrequencyCaps + 1.0 / highFrequencyCaps);
    }

    // ---- perpendicular to the wide face: excluded, and edge-crowded by the aspect ratio ----
    double lossPerpendicular = 0;
    if (!profile.empty()) {
        const double edgeCrowdingFactor = calculate_edge_crowding_factor(wideDimension, thinDimension);
        // Stacked flat conductors share the exclusion (calculate_stack_sharing_numbers): 1/n^2 of the isolated loss.
        const double stackSharingNumber = _stackSharingNumber ? _stackSharingNumber.value() : 1.0;
        const double highFrequencyPerpendicular = 0.5 * edgeCrowdingFactor * surfaceResistance * integralPerpendicularSquared /
                                                  (stackSharingNumber * stackSharingNumber);
        // LF: the vector-potential variance across the face (omega^2), which for a uniform field
        // reduces to the y-term of the same equation (8).
        const double sampleStep = wideDimension / double(profile.size());
        double integralFluxVariance = 0;
        auto accumulateFluxVariance = [&](const std::vector<double>& fieldProfile) {
            std::vector<double> fluxFunction(fieldProfile.size());
            double cumulativeFlux = 0;
            for (size_t i = 0; i < fieldProfile.size(); ++i) {
                cumulativeFlux += -vacuumPermeability * fieldProfile[i] * sampleStep;
                fluxFunction[i] = cumulativeFlux;
            }
            const double fluxMean = std::accumulate(fluxFunction.begin(), fluxFunction.end(), 0.0) / double(fluxFunction.size());
            for (double flux : fluxFunction) {
                integralFluxVariance += pow(flux - fluxMean, 2) * sampleStep;
            }
        };
        accumulateFluxVariance(profile);
        if (!quadraturePerpendicularProfile.empty()) {
            accumulateFluxVariance(quadraturePerpendicularProfile);
        }
        const double lowFrequencyPerpendicular = pow(angularFrequency, 2) * thinDimension /
                                                 (2 * resistivity) * integralFluxVariance;
        if (lowFrequencyPerpendicular > 0 && highFrequencyPerpendicular > 0) {
            lossPerpendicular = 1.0 / (1.0 / lowFrequencyPerpendicular + 1.0 / highFrequencyPerpendicular);
        }
    }

    return lossParallel + lossPerpendicular;
}

double WindingProximityEffectLossesLammeranerModel::calculate_turn_losses(const Wire& wire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    double proximityFactor;
    auto optionalproximityFactor = try_get_proximity_factor(wire, frequency, temperature);

    if (optionalproximityFactor) {
        proximityFactor = optionalproximityFactor.value();
    }
    else {
        proximityFactor = calculate_proximity_factor(wire, frequency, temperature);
        set_proximity_factor(wire, frequency, temperature, proximityFactor);
    }

    // BUG-004 FIX: Use mean of |H|^2 instead of averaging components separately
    double He2_sum = 0;
    for (auto& datum : data) {
        He2_sum += pow(datum.get_real(), 2) + pow(datum.get_imaginary(), 2);
    }
    double He2_mean = He2_sum / data.size();

    double turnLosses = He2_mean * proximityFactor;
    turnLosses *= wire.get_number_conductors().value();

    if (std::isnan(turnLosses)) {
        throw NaNResultException("NaN found in Lammeraner's model for proximity effect losses");
    }

    return turnLosses;
}


/**
 * @brief Calculates proximity factor using Dowell's analytical method for transformer windings.
 * 
 * Based on: "Effects of eddy currents in transformer windings" by P. L. Dowell
 * Proceedings of the IEE, Vol. 113, No. 8, August 1966
 * https://ieeexplore.ieee.org/document/5247417
 * 
 * Dowell's method models rectangular conductors in layered windings. The AC resistance
 * ratio FR (Eq. 10) is decomposed into skin effect (M') and proximity effect (D') parts:
 * 
 *   FR = M' + (m² - 1)/3 · D'                                    (Eq. 10)
 * 
 * where the proximity contribution uses the D function:
 * 
 *   M = αh · coth(αh)                                             (Eq. 32)
 *   D = 2αh · tanh(αh/2)                                          (Eq. 33)
 * 
 * with:
 * - α = (1+j)/δ, the complex propagation constant
 * - δ = skin depth = √(2ρ/(ωμ₀))
 * - h = conductor height (dimension in the direction of field penetration)
 * - M' and D' are the real parts of M and D, respectively
 * 
 * For round conductors, Dowell's approach replaces them with equivalent-area square
 * conductors (Section 3, Fig. 3 of the paper), yielding h = d·√(π/4).
 * 
 * The proximity factor for a single conductor of width a and height h exposed to
 * external field He gives losses per unit length:
 * 
 *   P_prox/l = (a · ρ / h) · He² · D'
 * 
 * @param wire Wire object containing conductor geometry
 * @param frequency Operating frequency [Hz]
 * @param temperature Operating temperature [K]
 * @return Proximity factor for loss calculation [Ω·m per (A/m)²]
 */
namespace {
// Dowell's conductor: width a and height h (the dimension the field penetrates); a round conductor or a litz strand is
// the square of the same area (Section 3, Fig. 3 of the paper), h = d sqrt(pi/4).
std::pair<double, double> dowell_conductor_width_and_height(const Wire& wire) {
    if (wire.get_type() == WireType::PLANAR || wire.get_type() == WireType::RECTANGULAR || wire.get_type() == WireType::FOIL) {
        if (!wire.get_conducting_width()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting width in wire");
        }
        if (!wire.get_conducting_height()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting height in wire");
        }
        return {resolve_dimensional_values(wire.get_conducting_width().value()), resolve_dimensional_values(wire.get_conducting_height().value())};
    }
    else if (wire.get_type() == WireType::ROUND) {
        double d = resolve_dimensional_values(wire.get_conducting_diameter().value());
        return {d * sqrt(std::numbers::pi / 4.0), d * sqrt(std::numbers::pi / 4.0)};
    }
    else if (wire.get_type() == WireType::LITZ) {
        auto strand = wire.resolve_strand();
        double d = resolve_dimensional_values(strand.get_conducting_diameter());
        return {d * sqrt(std::numbers::pi / 4.0), d * sqrt(std::numbers::pi / 4.0)};
    }
    throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
}

// D' = Re[2 alpha h tanh(alpha h / 2)], alpha = (1 + j) / delta (Dowell's Eq. 33).
double dowell_proximity_function(double h, double skinDepth) {
    std::complex<double> alpha(1.0, 1.0);
    alpha /= skinDepth;
    std::complex<double> ah = alpha * h;
    std::complex<double> D = 2.0 * ah * std::tanh(ah / 2.0);
    return D.real();
}
}  // namespace

double WindingProximityEffectLossesDowellModel::calculate_proximity_function(const Wire& wire, double frequency, double temperature) {
    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);
    return dowell_kernels::proximity_function_of_conductor(dowell_kernels::proximity_function_conductor_height(wire), skinDepth);
}

double dowell_kernels::proximity_function_conductor_height(const Wire& wire) {
    return dowell_conductor_width_and_height(wire).second;
}

double dowell_kernels::proximity_function_of_conductor(double conductorHeight, double skinDepth) {
    double D_prime = dowell_proximity_function(conductorHeight, skinDepth);
    if (std::isnan(D_prime)) {
        throw NaNResultException("NaN found in Dowell's proximity function");
    }
    return D_prime;
}

double WindingProximityEffectLossesDowellModel::calculate_proximity_factor(const Wire& wire, double frequency, double temperature) {
    auto& resistivityModel = get_cached_resistivity_model(); // PERF-003: cached
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);
    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);
    auto [a, h] = dowell_conductor_width_and_height(wire);
    double D_prime = dowell_proximity_function(h, skinDepth);

    // Proximity factor: P_prox/l = factor · He²
    // Derived from Dowell's leakage impedance (Eq. 8) for a single conductor
    // of width a and height h exposed to external field He:
    //   factor = a · ρ · D' / h
    //
    // Dimensional analysis: [m] · [Ω·m] · [1] / [m] = [Ω·m]
    // Then: [Ω·m] · [A²/m²] = [W/m] ✓
    double factor = a * resistivity * D_prime / h;

    if (std::isnan(factor)) {
        throw NaNResultException("NaN found in Dowell's proximity factor");
    }

    return factor;
}

double WindingProximityEffectLossesDowellModel::calculate_turn_losses(const Wire& inputWire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    Wire wire = inputWire;   // a copy: it gets one conductor below when it states none
    double proximityFactor;
    auto optionalproximityFactor = try_get_proximity_factor(wire, frequency, temperature);

    if (optionalproximityFactor) {
        proximityFactor = optionalproximityFactor.value();
    }
    else {
        proximityFactor = calculate_proximity_factor(wire, frequency, temperature);
        set_proximity_factor(wire, frequency, temperature, proximityFactor);
    }

    // Use RMS of |H|² (consistent with Rossmanith, Albach, and Lammeraner models)
    double He2_sum = 0;
    for (auto& datum : data) {
        if (std::isnan(datum.get_real())) {
            throw NaNResultException("NaN found in Dowell proximity losses calculation");
        }
        if (std::isnan(datum.get_imaginary())) {
            throw NaNResultException("NaN found in Dowell proximity losses calculation");
        }
        He2_sum += pow(datum.get_real(), 2) + pow(datum.get_imaginary(), 2);
    }
    double He2_rms = He2_sum / data.size();

    double turnLosses = proximityFactor * He2_rms;

    if (!wire.get_number_conductors()) {
        wire.set_number_conductors(1);
    }
    turnLosses *= wire.get_number_conductors().value();

    if (std::isnan(turnLosses)) {
        throw NaNResultException("NaN found in Dowell's model for proximity effect losses: frequency=" +
            std::to_string(frequency) + ", proximityFactor=" + std::to_string(proximityFactor) +
            ", He2_rms=" + std::to_string(He2_rms));
    }

    return turnLosses;
}

// =============================================================================
// NAN & SULLIVAN 2003 — Modified Dowell for round conductors
// =============================================================================
double WindingProximityEffectLossesNanModel::calculate_proximity_factor(const Wire& wire, double frequency, double temperature) {
    auto& resistivityModel = get_cached_resistivity_model();
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);
    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);

    double d = 0;
    if (wire.get_type() == WireType::ROUND) {
        d = resolve_dimensional_values(wire.get_conducting_diameter().value());
    }
    else if (wire.get_type() == WireType::LITZ) {
        auto strand = wire.resolve_strand();
        d = resolve_dimensional_values(strand.get_conducting_diameter());
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
            "Nan/Sullivan 2003 model only supports ROUND and LITZ wire");
    }

    double X = d / skinDepth;  // Eq. 16

    // Default fitted coefficients for square packing (v/d≈1, h/d≈1), Table I
    constexpr double k1 = 1.45, k2 = 0.33;
    constexpr double K  = 0.29, b  = 1.1, n = 3.0, w = 0.54;

    // Modified Dowell function G' (Eq. 15)
    double sqk2X = std::sqrt(k2) * X;
    double G_mod = k1 * std::sqrt(k2) * X
                 * (std::sinh(sqk2X) - std::sin(sqk2X))
                 / (std::cosh(sqk2X) + std::cos(sqk2X));

    // Smooth transition function g(X) (Eq. 17)
    double three_n = 3.0 * n;
    double g_smooth = K * X / std::pow(std::pow(X, -three_n) + std::pow(b, three_n), 1.0 / three_n);

    // Weighted combination (Eq. 18)
    double G = (1.0 - w) * G_mod + w * g_smooth;

    // Convert: P/l = G * H²/σ  →  factor [Ω·m] = G * ρ
    double factor = G * resistivity;

    if (std::isnan(factor))
        throw NaNResultException("NaN in Nan/Sullivan proximity factor");
    return factor;
}

double WindingProximityEffectLossesNanModel::calculate_turn_losses(const Wire& inputWire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    Wire wire = inputWire;   // a copy: it gets one conductor below when it states none
    double proximityFactor;
    auto opt = try_get_proximity_factor(wire, frequency, temperature);
    if (opt) { proximityFactor = opt.value(); }
    else {
        proximityFactor = calculate_proximity_factor(wire, frequency, temperature);
        set_proximity_factor(wire, frequency, temperature, proximityFactor);
    }
    double He2_sum = 0;
    for (auto& d : data) {
        if (std::isnan(d.get_real()) || std::isnan(d.get_imaginary()))
            throw NaNResultException("NaN in field data for Nan proximity model");
        He2_sum += pow(d.get_real(), 2) + pow(d.get_imaginary(), 2);
    }
    double turnLosses = proximityFactor * He2_sum / data.size();
    if (!wire.get_number_conductors()) wire.set_number_conductors(1);
    turnLosses *= wire.get_number_conductors().value();
    if (std::isnan(turnLosses))
        throw NaNResultException("NaN in Nan model turn losses: f=" + std::to_string(frequency));
    return turnLosses;
}


// =============================================================================
// WOJDA & KAZIMIERCZUK 2012 — Field-averaging proximity model
// =============================================================================
double WindingProximityEffectLossesWojdaModel::calculate_proximity_factor(const Wire& wire, double frequency, double temperature) {
    auto& resistivityModel = get_cached_resistivity_model();
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);
    auto constants = Constants();
    double mu0   = constants.vacuumPermeability;
    double omega  = 2.0 * std::numbers::pi * frequency;
    double factor;

    auto wt = wire.get_type();
    if (wt == WireType::FOIL || wt == WireType::PLANAR) {
        // Eq. 42: per-turn per-metre proximity factor
        // R_pe/l = ηh²·μ₀²·ω²·h / (12·ρ·b)  where ηh = h/p ≈ 1 for dense foil
        double h = resolve_dimensional_values(wire.get_conducting_height().value());
        double bw = resolve_dimensional_values(wire.get_conducting_width().value());
        // ABT #837: the breadth belongs in the NUMERATOR and the constant is 24, not 12.
        // Dimensions settle it: mu0^2*omega^2*h^3/(rho*bw) is Ohm/m, so multiplied by H^2 it
        // gives W/m^3 where the aggregator needs W/m — the factor was out by 1/bw^2. The
        // standard thin-slab low-frequency eddy result, with the PEAK-amplitude convention
        // MKF uses throughout, is
        //     P/l = bw * h^3 * mu0^2 * omega^2 * H^2 / (24 * rho)
        // For a 4 x 0.9 mm conductor the old expression read ~2.7e5x HIGH.
        factor = std::pow(mu0, 2) * std::pow(omega, 2) * std::pow(h, 3) * bw
               / (24.0 * resistivity);
    }
    else if (wt == WireType::RECTANGULAR) {
        // Same form as foil (Eq. 42/45), same ABT #837 correction:
        double h  = resolve_dimensional_values(wire.get_conducting_height().value());
        double bw = resolve_dimensional_values(wire.get_conducting_width().value());
        factor = std::pow(mu0, 2) * std::pow(omega, 2) * std::pow(h, 3) * bw
               / (24.0 * resistivity);
    }
    else if (wt == WireType::ROUND || wt == WireType::LITZ) {
        // Eq. 70: R_pe = ηb²·π²·μ₀²·ω²·Nl²·lT·d² / (576·ρ)
        // Per-conductor per-metre, single layer (Nl=1):
        //   factor = π·μ₀²·ω²·d⁴ / (128·ρ)  (consistent with Sullivan SFD at low
        //   freq, which matches the exact LF cylinder result — π² was π too high)
        double d;
        if (wt == WireType::ROUND) {
            d = resolve_dimensional_values(wire.get_conducting_diameter().value());
        }
        else {
            auto strand = wire.resolve_strand();
            d = resolve_dimensional_values(strand.get_conducting_diameter());
        }

    // ABT #837: the SFD form is a LOW-FREQUENCY asymptote — it grows as omega^2 forever, while
    // true proximity loss saturates towards sqrt(f) once the field stops penetrating. Outside
    // d << delta the over-prediction runs away as (r/delta)^3: ~25% at r/delta = 1, but 119x by
    // r/delta ~ 7.6 (d = 1 mm at 1 MHz), which the model used to report silently. Refuse beyond
    // the same r/delta <= 1 bound the Lammeraner proximity model uses, and say "only valid for"
    // so the model sweeps record it as a declined combination rather than a crash
    // (TestWindingLosses.cpp, ABT #376/#116).
    {
        const double skinDepthForBound = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);
        const double normalisedRadius = (d / 2) / skinDepthForBound;
        if (normalisedRadius > 1.0) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Wojda proximity model is only valid for low frequencies where the conductor is "
                "small against the skin depth (radius/skin_depth <= 1); here it is " +
                std::to_string(normalisedRadius) + ", where this squared-field-derivative form "
                "over-predicts by roughly (radius/skin_depth)^3. Use FERREIRA or ROSSMANITH, which "
                "evaluate the exact Kelvin-function factor at any frequency.");
        }
    }
        factor = std::numbers::pi * std::pow(mu0, 2) * std::pow(omega, 2) * std::pow(d, 4)
               / (128.0 * resistivity);
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown wire type for Wojda model");
    }

    if (std::isnan(factor))
        throw NaNResultException("NaN in Wojda proximity factor");
    return factor;
}

double WindingProximityEffectLossesWojdaModel::calculate_turn_losses(const Wire& inputWire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    Wire wire = inputWire;   // a copy: it gets one conductor below when it states none
    double proximityFactor;
    auto opt = try_get_proximity_factor(wire, frequency, temperature);
    if (opt) { proximityFactor = opt.value(); }
    else {
        proximityFactor = calculate_proximity_factor(wire, frequency, temperature);
        set_proximity_factor(wire, frequency, temperature, proximityFactor);
    }
    double He2_sum = 0;
    for (auto& d : data) {
        if (std::isnan(d.get_real()) || std::isnan(d.get_imaginary()))
            throw NaNResultException("NaN in field data for Wojda proximity model");
        He2_sum += pow(d.get_real(), 2) + pow(d.get_imaginary(), 2);
    }
    double turnLosses = proximityFactor * He2_sum / data.size();
    if (!wire.get_number_conductors()) wire.set_number_conductors(1);
    turnLosses *= wire.get_number_conductors().value();
    if (std::isnan(turnLosses))
        throw NaNResultException("NaN in Wojda model turn losses: f=" + std::to_string(frequency));
    return turnLosses;
}


// =============================================================================
// SULLIVAN SFD 2001 — Squared-Field-Derivative method
// =============================================================================
double WindingProximityEffectLossesSullivanModel::calculate_proximity_factor(const Wire& wire, double frequency, double temperature) {
    auto& resistivityModel = get_cached_resistivity_model();
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);
    auto constants = Constants();
    double mu0  = constants.vacuumPermeability;
    double omega = 2.0 * std::numbers::pi * frequency;

    double d = 0;
    if (wire.get_type() == WireType::ROUND) {
        d = resolve_dimensional_values(wire.get_conducting_diameter().value());
    }
    else if (wire.get_type() == WireType::LITZ) {
        auto strand = wire.resolve_strand();
        d = resolve_dimensional_values(strand.get_conducting_diameter());
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
            "Sullivan SFD model only supports ROUND and LITZ wire");
    }


    // ABT #837: the SFD form is a LOW-FREQUENCY asymptote — it grows as omega^2 forever, while
    // true proximity loss saturates towards sqrt(f) once the field stops penetrating. Outside
    // d << delta the over-prediction runs away as (r/delta)^3: ~25% at r/delta = 1, but 119x by
    // r/delta ~ 7.6 (d = 1 mm at 1 MHz), which the model used to report silently. Refuse beyond
    // the same r/delta <= 1 bound the Lammeraner proximity model uses, and say "only valid for"
    // so the model sweeps record it as a declined combination rather than a crash
    // (TestWindingLosses.cpp, ABT #376/#116).
    {
        const double skinDepthForBound = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);
        const double normalisedRadius = (d / 2) / skinDepthForBound;
        if (normalisedRadius > 1.0) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "Sullivan SFD proximity model is only valid for low frequencies where the conductor is "
                "small against the skin depth (radius/skin_depth <= 1); here it is " +
                std::to_string(normalisedRadius) + ", where this squared-field-derivative form "
                "over-predicts by roughly (radius/skin_depth)^3. Use FERREIRA or ROSSMANITH, which "
                "evaluate the exact Kelvin-function factor at any frequency.");
        }
    }
    // Appendix A, Eq. (1): P_inst/l = (π·d⁴)/(128·ρ) · |dB/dt|²
    // For sinusoidal B=μ₀·H·sin(ωt): <|dB/dt|²> = μ₀²·ω²·H²_rms
    // → factor [Ω·m] = π·μ₀²·ω²·d⁴ / (128·ρ)
    double factor = std::numbers::pi * std::pow(mu0, 2) * std::pow(omega, 2) * std::pow(d, 4)
                  / (128.0 * resistivity);

    if (std::isnan(factor))
        throw NaNResultException("NaN in Sullivan SFD proximity factor");
    return factor;
}

double WindingProximityEffectLossesSullivanModel::calculate_turn_losses(const Wire& inputWire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    Wire wire = inputWire;   // a copy: it gets one conductor below when it states none
    double proximityFactor;
    auto opt = try_get_proximity_factor(wire, frequency, temperature);
    if (opt) { proximityFactor = opt.value(); }
    else {
        proximityFactor = calculate_proximity_factor(wire, frequency, temperature);
        set_proximity_factor(wire, frequency, temperature, proximityFactor);
    }
    double He2_sum = 0;
    for (auto& d : data) {
        if (std::isnan(d.get_real()) || std::isnan(d.get_imaginary()))
            throw NaNResultException("NaN in field data for Sullivan SFD proximity model");
        He2_sum += pow(d.get_real(), 2) + pow(d.get_imaginary(), 2);
    }
    double turnLosses = proximityFactor * He2_sum / data.size();
    if (!wire.get_number_conductors()) wire.set_number_conductors(1);
    turnLosses *= wire.get_number_conductors().value();
    if (std::isnan(turnLosses))
        throw NaNResultException("NaN in Sullivan SFD model turn losses: f=" + std::to_string(frequency));
    return turnLosses;
}


// =============================================================================
// BARTOLI ET AL. 1996 — Litz-wire internal + external proximity
// =============================================================================
double WindingProximityEffectLossesBartoliModel::calculate_proximity_factor(const Wire& wire, double frequency, double temperature) {
    auto& resistivityModel = get_cached_resistivity_model();
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);
    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);

    double d_s = 0;
    int    n_s = 1;

    if (wire.get_type() == WireType::ROUND) {
        d_s = resolve_dimensional_values(wire.get_conducting_diameter().value());
        n_s = 1;
    }
    else if (wire.get_type() == WireType::LITZ) {
        auto strand = wire.resolve_strand();
        d_s = resolve_dimensional_values(strand.get_conducting_diameter());
        n_s = wire.get_number_conductors().value_or(1);
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
            "Bartoli model only supports ROUND and LITZ wire");
    }

    // Kelvin-Bessel proximity variable. The paper (Bartoli et al., PESC'96, Eq. 4,
    // DOI 10.1109/PESC.1996.548808) uses gamma = d/(delta*sqrt(2)); this bridge is
    // written in y = d*sqrt(2)/delta = 2*gamma. Both asymptote coefficients below
    // are for THIS convention.
    double y_s = d_s * std::sqrt(2.0) / skinDepth;

    // Proximity Bessel factor K2(y), bridging the exact Kelvin-function limits
    // (ABT #115, verified against the paper + physical anchors):
    //   Low-freq  (y->0): K2 = y^4/256 -> factor 2*pi*rho*K2 = pi*mu0^2*w^2*d^4/(128*rho),
    //     the classical uniform-field cylinder eddy factor (same constant as the
    //     Sullivan SFD model above). The former y^4/64 was calibrated for y = d/delta
    //     and over-counted low-frequency proximity by exactly 4x.
    //   High-freq (y->inf): K2 = y/(2*sqrt(2)) -> factor pi*rho*d/delta, the exact
    //     Kelvin/Bessel asymptote (matches Rossmanith's 2*pi*rho*Re[alpha*I1/I0] -> 2*pi*rho*r/delta).
    //   Smooth Pade (harmonic-mean) bridge between them.
    double K2;
    if (y_s < 0.01) {
        K2 = std::pow(y_s, 4) / 256.0;
    }
    else {
        double low  = std::pow(y_s, 4) / 256.0;
        double high = y_s / (2.0 * std::sqrt(2.0));
        K2 = (low * high) / (low + high);   // harmonic mean → low for small y, high for large y
    }

    // External proximity factor per strand: factor_ext = 2π·ρ·K2 (Eq. 10 converted)
    double factor_ext = 2.0 * std::numbers::pi * resistivity * K2;

    double factor = factor_ext;

    // Internal proximity (strand-to-strand) for litz only (Eq. 13):
    //   Contribution ≈ k_s · K2 · factor_ext  with 50% reduction for twisted litz
    if (wire.get_type() == WireType::LITZ && n_s > 1) {
        // Packing factor k_s = n_s · d_s² / d_outer²
        double d_outer = 0;
        if (wire.get_conducting_diameter())
            d_outer = resolve_dimensional_values(wire.get_conducting_diameter().value());
        else if (wire.get_outer_diameter())
            d_outer = resolve_dimensional_values(wire.get_outer_diameter().value());

        if (d_outer > 0) {
            double k_s = n_s * std::pow(d_s, 2) / std::pow(d_outer, 2);
            // NOTE (ABT #115, checked against the paper): this is a HEURISTIC, not the
            // paper's Eq. 16. Bartoli's internal term is driven by the bundle's OWN
            // current (eta2^2 * p/(2*pi) with the strand-spacing porosity eta2), while
            // this scales the EXTERNAL-field factor by 0.5*packing (the 0.5 is the
            // Section-II twisted-wire reduction). Kept because the porosity spacings
            // (t_s, t_0) are not available at this API level and the delivered field
            // already supersedes the paper's solenoid-field assumption; the exact
            // internal-bundle treatment lives in the Albach litz model.
            factor += 0.5 * k_s * factor_ext;
        }
    }

    if (std::isnan(factor))
        throw NaNResultException("NaN in Bartoli proximity factor");
    return factor;
}

double WindingProximityEffectLossesBartoliModel::calculate_turn_losses(const Wire& inputWire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    Wire wire = inputWire;   // a copy: it gets one conductor below when it states none
    double proximityFactor;
    auto opt = try_get_proximity_factor(wire, frequency, temperature);
    if (opt) { proximityFactor = opt.value(); }
    else {
        proximityFactor = calculate_proximity_factor(wire, frequency, temperature);
        set_proximity_factor(wire, frequency, temperature, proximityFactor);
    }
    double He2_sum = 0;
    for (auto& d : data) {
        if (std::isnan(d.get_real()) || std::isnan(d.get_imaginary()))
            throw NaNResultException("NaN in field data for Bartoli proximity model");
        He2_sum += pow(d.get_real(), 2) + pow(d.get_imaginary(), 2);
    }
    double turnLosses = proximityFactor * He2_sum / data.size();
    if (!wire.get_number_conductors()) wire.set_number_conductors(1);
    turnLosses *= wire.get_number_conductors().value();
    if (std::isnan(turnLosses))
        throw NaNResultException("NaN in Bartoli model turn losses: f=" + std::to_string(frequency));
    return turnLosses;
}


// =============================================================================
// VANDELAC & ZIOGAS 1988 — F1/F2 proximity model (α=1 case)
// =============================================================================
double WindingProximityEffectLossesVandelacModel::calculate_proximity_factor(const Wire& wire, double frequency, double temperature) {
    auto& resistivityModel = get_cached_resistivity_model();
    auto resistivity = (*resistivityModel).get_resistivity(wire.resolve_material(), temperature);
    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(wire, frequency, temperature);

    double h = 0, a = 0;
    auto wt = wire.get_type();

    if (wt == WireType::FOIL || wt == WireType::PLANAR || wt == WireType::RECTANGULAR) {
        a = resolve_dimensional_values(wire.get_conducting_width().value());
        h = resolve_dimensional_values(wire.get_conducting_height().value());
    }
    else if (wt == WireType::ROUND) {
        // Eq. 12(b)/(c): round→square equivalence with same cross-section
        double d = resolve_dimensional_values(wire.get_conducting_diameter().value());
        a = d * std::sqrt(std::numbers::pi / 4.0);
        h = a;
    }
    else if (wt == WireType::LITZ) {
        auto strand = wire.resolve_strand();
        double d = resolve_dimensional_values(strand.get_conducting_diameter());
        a = d * std::sqrt(std::numbers::pi / 4.0);
        h = a;
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown wire type for Vandelac model");
    }

    // p = h / (δ·√2)   (Eq. 27, using δ = δ_actual)
    double p = h / (skinDepth * std::sqrt(2.0));

    // F1(p) = [sinh(2p) + sin(2p)] / [cosh(2p) - cos(2p)]  (Eq. 29)
    // F2(p) = [sinh(p)·cos(p) + cosh(p)·sin(p)] / [cosh(2p) - cos(2p)]  (Eq. 30)
    //
    // Pure-proximity kernel (α=1, β=0 in Vandelac & Ziogas Eq. 25):
    //   Q'_prox = (1 + α²)·F1 - 4α·F2 = 2·F1 - 4·F2
    // (the previous 2 -> 3 typo used (1+α²)=3, which corresponds to no valid α and
    //  breaks the DC limit — see below.)
    double kernel;
    if (p < 1e-4) {
        // As p→0 the individual F1→1/p and F2→1/(2p) BOTH diverge (the old
        // F1=1,F2=1/2 "Taylor" values were false), but the proximity combination
        // 2·F1 - 4·F2 → p³/3 → 0: proximity loss must vanish at DC (~ω²).
        // Evaluating 2F1-4F2 directly here is catastrophic cancellation (2e4-2e4),
        // so use the vanishing asymptote (≈0 at this threshold).
        kernel = 0.0;
    }
    else {
        double denom = std::cosh(2.0 * p) - std::cos(2.0 * p);
        double F1 = (std::sinh(2.0 * p) + std::sin(2.0 * p)) / denom;
        double F2 = (std::sinh(p) * std::cos(p) + std::cosh(p) * std::sin(p)) / denom;
        kernel = 2.0 * F1 - 4.0 * F2;
    }

    // Per-unit-length proximity loss for conductor width a, from Eq. 25 with the
    // g=2 (sine-harmonic) normalisation folded into the 1/2:
    //   P_prox/l = H²_e · a·ρ·(2·F1 - 4·F2) / (2·δ)
    double factor = a * resistivity * kernel / (2.0 * skinDepth);

    // Guard against negative factor at extreme p
    if (factor < 0) factor = 0;

    if (std::isnan(factor))
        throw NaNResultException("NaN in Vandelac proximity factor");
    return factor;
}

double WindingProximityEffectLossesVandelacModel::calculate_turn_losses(const Wire& inputWire, double frequency, std::vector<ComplexFieldPoint> data, double temperature) {
    Wire wire = inputWire;   // a copy: it gets one conductor below when it states none
    double proximityFactor;
    auto opt = try_get_proximity_factor(wire, frequency, temperature);
    if (opt) { proximityFactor = opt.value(); }
    else {
        proximityFactor = calculate_proximity_factor(wire, frequency, temperature);
        set_proximity_factor(wire, frequency, temperature, proximityFactor);
    }
    double He2_sum = 0;
    for (auto& d : data) {
        if (std::isnan(d.get_real()) || std::isnan(d.get_imaginary()))
            throw NaNResultException("NaN in field data for Vandelac proximity model");
        He2_sum += pow(d.get_real(), 2) + pow(d.get_imaginary(), 2);
    }
    double turnLosses = proximityFactor * He2_sum / data.size();
    if (!wire.get_number_conductors()) wire.set_number_conductors(1);
    turnLosses *= wire.get_number_conductors().value();
    if (std::isnan(turnLosses))
        throw NaNResultException("NaN in Vandelac model turn losses: f=" + std::to_string(frequency));
    return turnLosses;
}

// ============================================================================
// WANG_STACKED (ABT #1409)
// ============================================================================

double WindingProximityEffectLossesWangStackedModel::perpendicular_high_frequency_factor() const {
    if (!_perpendicularOutlineFactor) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "WANG_STACKED: no stack-outline factor was set for this turn");
    }
    return _perpendicularOutlineFactor.value();
}

double WindingProximityEffectLossesWangStackedModel::outline_integral(double A, double B, double v1, double v2) {
    // 64-point Gauss-Legendre. For a wide, flat outline (A > B) the integrand peaks within B/A of
    // v = 0; u = sin v, u = (B / sqrt(A^2 - B^2)) sinh t turns it into sqrt(1 - u^2) / sqrt(A^2 - B^2),
    // smooth in t. Checked against a 2e6-point trapezoid: within 4e-6 up to A/B = 100.
    static const std::pair<std::vector<double>, std::vector<double>> nodesAndWeights = []() {
        constexpr size_t n = 64;
        std::vector<double> nodes(n), weights(n);
        for (size_t i = 0; i < n; ++i) {
            double x = std::cos(std::numbers::pi * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5));
            double derivative = 0;
            for (int newton = 0; newton < 100; ++newton) {
                double p0 = 1, p1 = x;
                for (size_t k = 2; k <= n; ++k) {
                    double p2 = ((2.0 * static_cast<double>(k) - 1) * x * p1 - (static_cast<double>(k) - 1.0) * p0) / static_cast<double>(k);
                    p0 = p1;
                    p1 = p2;
                }
                derivative = static_cast<double>(n) * (x * p1 - p0) / (x * x - 1);
                double step = p1 / derivative;
                x -= step;
                if (std::abs(step) < 1e-15) {
                    break;
                }
            }
            nodes[i] = x;
            weights[i] = 2 / ((1 - x * x) * derivative * derivative);
        }
        return std::pair<std::vector<double>, std::vector<double>>{nodes, weights};
    }();
    const auto& nodes = nodesAndWeights.first;
    const auto& weights = nodesAndWeights.second;
    double total = 0;
    if (A > B) {
        double c = std::sqrt(A * A - B * B);
        double t1 = std::asinh(std::sin(v1) * c / B);
        double t2 = std::asinh(std::sin(v2) * c / B);
        for (size_t i = 0; i < nodes.size(); ++i) {
            double t = 0.5 * (t2 - t1) * nodes[i] + 0.5 * (t2 + t1);
            double u = B / c * std::sinh(t);
            total += weights[i] * std::sqrt(std::max(0.0, 1 - u * u)) / c;
        }
        return total * 0.5 * (t2 - t1);
    }
    for (size_t i = 0; i < nodes.size(); ++i) {
        double v = 0.5 * (v2 - v1) * nodes[i] + 0.5 * (v2 + v1);
        double sine = std::sin(v), cosine = std::cos(v);
        total += weights[i] * cosine * cosine / std::sqrt(A * A * sine * sine + B * B * cosine * cosine);
    }
    return total * 0.5 * (v2 - v1);
}

namespace {
// One flat conductor in its own (wide, stacking) frame, as the CoilMesher places its width samples.
// frameAngle: the angle of that frame. A toroid lays its turns radially, so each turn's frame is rotated by the turn's
// rotation (its polar angle), exactly as CoilMesherWangModel::generate_mesh_induced_turn reads it; elsewhere the frame is
// the axis-aligned one (angle 0). Only conductors in the same frame are parallel strips that can stack or touch.
struct FlatStackTurn { bool flat; bool wideAlongY; double wide; double thin; double alongWide; double alongStack; double frameAngle; };

// The frame angle of a turn and its centre expressed in that frame (x along the turn's width, y along its height).
// Throws for a toroid turn without rotation, as the CoilMesher does.
struct TurnFrame { double angle; double x; double y; };
TurnFrame turn_frame(const Turn& turn, bool toroidal) {
    const auto& coordinates = turn.get_coordinates();
    if (!toroidal) {
        return {0, coordinates[0], coordinates[1]};
    }
    if (!turn.get_rotation()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Toroidal cores should have rotation in the turn, even if it is 0");
    }
    const double angle = turn.get_rotation().value() / 180 * std::numbers::pi;
    const double cosine = std::cos(angle);
    const double sine = std::sin(angle);
    return {angle, coordinates[0] * cosine + coordinates[1] * sine, -coordinates[0] * sine + coordinates[1] * cosine};
}

bool same_frame(const FlatStackTurn& a, const FlatStackTurn& b) {
    return std::abs(a.frameAngle - b.frameAngle) <= 1e-9;
}

// The stacks of flat conductors: the transitive closure of "same orientation, same wide and thin size, centres within
// half a width of each other along the wide axis, slit between them (gap along the stacking axis) under half a width".
// Returns the stack root of every turn (a non-flat or isolated turn is its own root). Shared by WANG_STACKED (its stack
// outline) and MARTINEZ (its stack sharing number), so both models see the same stacks.
std::vector<size_t> flat_stack_roots(const std::vector<FlatStackTurn>& flatTurns) {
    const size_t numberTurns = flatTurns.size();
    std::vector<size_t> parent(numberTurns);
    for (size_t i = 0; i < numberTurns; ++i) {
        parent[i] = i;
    }
    auto root = [&](size_t i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };
    for (size_t i = 0; i < numberTurns; ++i) {
        const auto& a = flatTurns[i];
        if (!a.flat) {
            continue;
        }
        for (size_t j = i + 1; j < numberTurns; ++j) {
            const auto& b = flatTurns[j];
            if (!b.flat || b.wideAlongY != a.wideAlongY || !same_frame(a, b)) {
                continue;
            }
            double tolerance = 1e-9 * std::max(a.wide, b.wide);
            if (std::abs(a.wide - b.wide) > tolerance || std::abs(a.thin - b.thin) > tolerance) {
                continue;
            }
            if (std::abs(a.alongWide - b.alongWide) >= a.wide / 2) {
                continue;
            }
            double slit = std::abs(a.alongStack - b.alongStack) - a.thin;
            if (slit >= 0 && slit < a.wide / 2) {
                parent[root(i)] = root(j);
            }
        }
    }
    std::vector<size_t> roots(numberTurns);
    for (size_t i = 0; i < numberTurns; ++i) {
        roots[i] = root(i);
    }
    return roots;
}
} // namespace

std::vector<double> WindingProximityEffectLossesWangStackedModel::calculate_perpendicular_outline_factors(Coil coil) {
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("WANG_STACKED: the coil has no turns description");
    }
    const auto turns = coil.get_turns_description().value();
    size_t numberTurns = turns.size();
    std::vector<double> factors(numberTurns, 1.0);

    std::vector<FlatStackTurn> flatTurns(numberTurns);
    const bool toroidal = coil.resolve_bobbin().get_winding_window_shape() == WindingWindowShape::ROUND;
    for (size_t turnIndex = 0; turnIndex < numberTurns; ++turnIndex) {
        const auto& turn = turns[turnIndex];
        auto wire = coil.resolve_wire(coil.get_winding_index_by_name(turn.get_winding()));
        FlatStackTurn flatTurn{false, false, 0, 0, 0, 0, 0};
        if (wire.get_type() == WireType::RECTANGULAR || wire.get_type() == WireType::PLANAR || wire.get_type() == WireType::FOIL) {
            flatTurn.flat = true;
            flatTurn.wideAlongY = (wire.get_type() == WireType::FOIL);
            double width = wire.get_maximum_conducting_width();
            double height = wire.get_maximum_conducting_height();
            flatTurn.wide = flatTurn.wideAlongY ? height : width;
            flatTurn.thin = flatTurn.wideAlongY ? width : height;
            const auto frame = turn_frame(turn, toroidal);
            flatTurn.frameAngle = frame.angle;
            flatTurn.alongWide = flatTurn.wideAlongY ? frame.y : frame.x;
            flatTurn.alongStack = flatTurn.wideAlongY ? frame.x : frame.y;
        }
        flatTurns[turnIndex] = flatTurn;
    }

    const auto stackRoots = flat_stack_roots(flatTurns);
    std::map<size_t, std::vector<size_t>> stacks;
    for (size_t i = 0; i < numberTurns; ++i) {
        if (flatTurns[i].flat) {
            stacks[stackRoots[i]].push_back(i);
        }
    }
    for (auto& [stackRoot, members] : stacks) {
        if (members.size() < 2) {
            continue;  // an isolated conductor keeps Wang's own ellipse: factor 1
        }
        std::sort(members.begin(), members.end(), [&](size_t i, size_t j) { return flatTurns[i].alongStack < flatTurns[j].alongStack; });
        double wide = flatTurns[members[0]].wide;
        double thin = flatTurns[members[0]].thin;
        double minimumAlongWide = std::numeric_limits<double>::max();
        double maximumAlongWide = std::numeric_limits<double>::lowest();
        for (auto i : members) {
            minimumAlongWide = std::min(minimumAlongWide, flatTurns[i].alongWide);
            maximumAlongWide = std::max(maximumAlongWide, flatTurns[i].alongWide);
        }
        double A = (maximumAlongWide - minimumAlongWide + wide) / 2;
        double stackBottom = flatTurns[members.front()].alongStack - thin / 2;
        double stackTop = flatTurns[members.back()].alongStack + thin / 2;
        double B = (stackTop - stackBottom) / 2;
        double stackCentre = (stackTop + stackBottom) / 2;
        double a = wide / 2;
        double b = thin / 2;
        double isolated = (a + b) * (a + b) * outline_integral(a, b, -std::numbers::pi / 2, std::numbers::pi / 2);
        auto angleAt = [&](double position) { return std::asin(std::clamp((position - stackCentre) / B, -1.0, 1.0)); };
        for (size_t k = 0; k < members.size(); ++k) {
            size_t i = members[k];
            double lower = (k == 0) ? stackBottom : (flatTurns[members[k - 1]].alongStack + flatTurns[i].alongStack) / 2;
            double upper = (k + 1 == members.size()) ? stackTop : (flatTurns[members[k + 1]].alongStack + flatTurns[i].alongStack) / 2;
            factors[i] = (A + B) * (A + B) * outline_integral(A, B, angleAt(lower), angleAt(upper)) / isolated;
        }
    }
    return factors;
}

std::vector<double> WindingProximityEffectLossesMartinezModel::calculate_stack_sharing_numbers(Coil coil) {
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Martinez stack sharing: the coil has no turns description");
    }
    const auto turns = coil.get_turns_description().value();
    const size_t numberTurns = turns.size();
    // Each flat turn in its own (wide, normal) frame, as the CoilMesher places its width samples (FOIL wide along y).
    std::vector<FlatStackTurn> flatTurns(numberTurns, FlatStackTurn{false, false, 0, 0, 0, 0, 0});
    const bool toroidal = coil.resolve_bobbin().get_winding_window_shape() == WindingWindowShape::ROUND;
    for (size_t turnIndex = 0; turnIndex < numberTurns; ++turnIndex) {
        const auto& turn = turns[turnIndex];
        auto wire = coil.resolve_wire(coil.get_winding_index_by_name(turn.get_winding()));
        // A foil's reaction on the normal field of its neighbours is already in the field every turn sees: the field
        // solver screens whatever crosses a foil by its strip transmission T (MagneticField.h, ScreeningStrip). Sharing
        // the exclusion with a foil as well counts that same mutual reaction twice (on the E42 foil stack beside a 1 mm
        // gap it took the gap-side/outermost foil F_R ratio from 134 to 46, OMFEM 1542), so foils neither share nor are
        // shared with.
        if (wire.get_type() != WireType::RECTANGULAR && wire.get_type() != WireType::PLANAR) {
            continue;
        }
        if (turn.get_coordinates().size() < 2) {
            throw CoilNotProcessedException("Martinez stack sharing: turn " + turn.get_name() + " has no 2D coordinates");
        }
        FlatStackTurn flatTurn{true, wire.get_type() == WireType::FOIL, 0, 0, 0, 0, 0};
        const double width = wire.get_maximum_conducting_width();
        const double height = wire.get_maximum_conducting_height();
        flatTurn.wide = flatTurn.wideAlongY ? height : width;
        flatTurn.thin = flatTurn.wideAlongY ? width : height;
        if (!(flatTurn.wide > 0) || !(flatTurn.thin > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Martinez stack sharing: the wire of turn " + turn.get_name() + " has a zero conducting dimension");
        }
        const auto frame = turn_frame(turn, toroidal);
        flatTurn.frameAngle = frame.angle;
        flatTurn.alongWide = flatTurn.wideAlongY ? frame.y : frame.x;
        flatTurn.alongStack = flatTurn.wideAlongY ? frame.x : frame.y;
        flatTurns[turnIndex] = flatTurn;
    }

    // ABT #1784 (Alf 2026-10-12): j runs over k's OWN stack only (flat_stack_roots, the grouping WANG_STACKED uses). The
    // derivation sets H_j = H_k ("every stacked conductor sees the same incident field"), which holds inside k's stack and
    // nowhere else: a narrow strip under the slit between two wide strips of another layer sits where G_jk diverges near
    // j's edge, and the sum over every flat turn of the window read n = -3.78 (down to -10.5) on
    // test_mas_autocomplete_json_2_548.json and inflated n to +15.8 under the centre of a wide strip.
    const auto stackRoots = flat_stack_roots(flatTurns);
    std::vector<double> sharingNumbers(numberTurns, 1.0);
    for (size_t k = 0; k < numberTurns; ++k) {
        const auto& induced = flatTurns[k];
        if (!induced.flat) {
            continue;
        }
        double coupled = induced.thin * induced.wide;  // the self term, t_k G_kk = t_k W_k
        for (size_t j = 0; j < numberTurns; ++j) {
            const auto& inducing = flatTurns[j];
            // Strips in different frames (two toroid turns at different polar angles) are not parallel: they neither
            // stack nor overlap in this model.
            if (j == k || !inducing.flat || inducing.wideAlongY != induced.wideAlongY || !same_frame(inducing, induced)) {
                continue;
            }
            const double s = inducing.alongWide - induced.alongWide;
            const double d = std::abs(inducing.alongStack - induced.alongStack);
            const double halfWide = inducing.wide / 2;
            if (d == 0 && std::abs(s) <= halfWide + induced.wide / 2) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "Martinez stack sharing: flat turns " + turns[j].get_name() + " and " +
                                            turns[k].get_name() + " overlap");
            }
            if (stackRoots[j] != stackRoots[k]) {
                continue;
            }
            auto primitive = [&](double u) {
                double value = u - s / 2 * std::log(u * u + d * d);
                if (d > 0) {
                    value -= d * std::atan(u / d);
                }
                return value;
            };
            coupled += inducing.thin * (primitive(s + halfWide) - primitive(s - halfWide));
        }
        const double sharingNumber = coupled / (induced.thin * induced.wide);
        if (!(sharingNumber > 0) || !std::isfinite(sharingNumber)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Martinez stack sharing: turn " + turns[k].get_name() +
                                       " reads a non-positive sharing number " + std::to_string(sharingNumber));
        }
        sharingNumbers[k] = sharingNumber;
    }
    return sharingNumbers;
}

} // namespace OpenMagnetics
