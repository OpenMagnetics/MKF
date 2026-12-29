#include "physical_models/MagneticField.h"
#include "support/MasAccess.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include "constructive_models/Wire.h"
#include "constructive_models/Magnetic.h"
#include "support/CoilMesher.h"
#include "processors/WaveformProcessor.h"
#include "Models.h"
#include "physical_models/Reluctance.h"
#include "processors/MagneticSimulator.h"
#include "physical_models/InitialPermeability.h"
#include "physical_models/MagnetizingInductance.h"
#include <map>
#include <limits>
#include <tuple>
#include "physical_models/WindingOhmicLosses.h"
#include "support/Settings.h"
#include "support/Utils.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <magic_enum.hpp>

// Some platforms (Emscripten, Apple libc++) don't have std::comp_ellint_1/2
// Use custom implementations from Utils.h via namespace injection
#if defined(__EMSCRIPTEN__) || defined(__APPLE__)
namespace std {
    using OpenMagnetics::comp_ellint_1;
    using OpenMagnetics::comp_ellint_2;
}
#endif
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <numbers>
#include <complex>
#include <condition_variable>
#include <atomic>
#include <list>
#include <memory>
#include <mutex>
#if defined(__linux__) && !defined(__EMSCRIPTEN__)
#include <sys/mman.h>
#endif
#include <streambuf>
#include <vector>
#include <list>
#include <set>
#include <array>
#include "support/EigenPrivate.h"
#include "support/BorderedBlockLu.h"
#include "support/HierarchicalMatrix.h"
#include <memory>
#include <mutex>
#include "support/Exceptions.h"

#include <unordered_map>
#include <thread>
#include <exception>
namespace OpenMagnetics {

// Where a toroid inducing source acts (CoilMesherCenterModel::generate_mesh_inducing_turn).
enum class ToroidRegion { EVERYWHERE, BORE, EXTERIOR, FERRITE };

namespace {

std::pair<ToroidRegion, bool> region_of_inducing_label(const std::optional<std::string>& label);

// Everything the turn-to-point kernel sum reads besides the currents: the mesh (every
// field-point attribute but its value), the winding of each turn filament, the field model,
// the wires and the core geometry the exclusions test. Compared exactly; the hash only
// narrows the search.
struct TurnSumsKey {
    std::vector<double> numbers;
    std::vector<std::string> strings;
    bool operator==(const TurnSumsKey&) const = default;
};

size_t hash_turn_sums_key(const TurnSumsKey& key) {
    // FNV-1a over the bytes.
    uint64_t hash = 1469598103934665603ULL;
    auto mix = [&hash](const void* data, size_t size) {
        auto bytes = static_cast<const unsigned char*>(data);
        for (size_t index = 0; index < size; ++index) {
            hash ^= bytes[index];
            hash *= 1099511628211ULL;
        }
    };
    mix(key.numbers.data(), key.numbers.size() * sizeof(double));
    for (const auto& text : key.strings) {
        mix(text.data(), text.size());
        mix("\0", 1);
    }
    return static_cast<size_t>(hash);
}

struct TurnSumsEntry {
    size_t hash;
    TurnSumsKey key;
    // Per winding, the filament position its currents are measured against; none when the
    // winding carried no current when the sums were built.
    std::vector<std::optional<size_t>> anchorPerWinding;
    // Per filament position: its current over its winding's anchor current.
    std::vector<double> relativeCurrentPerPosition;
    // Per induced point, per winding: (Hx, Hy) of the winding's turns with unit anchor current.
    std::vector<std::vector<std::pair<double, double>>> unitFieldPerInducedPointPerWinding;
    // Per induced point: the unit-anchor fields that cross foil strips, grouped by winding and strips (ABT #1645).
    // They are kept apart because their transmission depends on the harmonic.
    std::vector<std::vector<ScreenedFieldSum>> screenedPerInducedPoint;
    size_t bytes;
};

struct TurnSumsCache {
    std::mutex mutex;
    std::list<TurnSumsEntry> entries;  // most recently used first
    size_t bytes = 0;
    size_t hits = 0;
    size_t misses = 0;
};

TurnSumsCache& turn_sums_cache() {
    static TurnSumsCache cache;
    return cache;
}

size_t turn_sums_entry_bytes(const TurnSumsEntry& entry) {
    size_t bytes = sizeof(TurnSumsEntry) + entry.key.numbers.size() * sizeof(double) +
                   entry.anchorPerWinding.size() * sizeof(std::optional<size_t>) + entry.relativeCurrentPerPosition.size() * sizeof(double);
    for (const auto& text : entry.key.strings) {
        bytes += sizeof(std::string) + text.size();
    }
    for (const auto& perWinding : entry.unitFieldPerInducedPointPerWinding) {
        bytes += sizeof(perWinding) + perWinding.size() * sizeof(std::pair<double, double>);
    }
    for (const auto& perPoint : entry.screenedPerInducedPoint) {
        bytes += sizeof(perPoint);
        for (const auto& sum : perPoint) {
            bytes += sizeof(sum) + sum.strips.size() * sizeof(uint32_t);
        }
    }
    return bytes;
}

// Two currents that should be equal up to rounding.
bool currents_agree(double actual, double expected) {
    return std::abs(actual - expected) <= 1e-9 * std::max(std::abs(actual), std::abs(expected));
}

// The round-wire eddy reaction's solve (ABT #2267): relative residual it reaches.
constexpr double dipoleSolveTolerance = 1e-12;

// Restarted GMRES (Saad and Schultz) for a complex system given by its product, from the right-hand side as the first guess
// (the systems it solves are the identity plus a reaction). Modified Gram-Schmidt run twice, complex Givens rotations, and
// the true residual checked at every restart: it returns only a solution that reaches the tolerance, and throws otherwise.
template <typename Apply>
Eigen::VectorXcd solve_gmres(const Apply& apply, const Eigen::VectorXcd& rhs, double tolerance, const std::string& context) {
    const Eigen::Index size = rhs.size();
    const double rhsNorm = rhs.norm();
    if (!(rhsNorm > 0)) {
        return Eigen::VectorXcd::Zero(size);
    }
    const Eigen::Index restart = std::min<Eigen::Index>(size, 60);
    constexpr int maximumCycles = 50;
    Eigen::VectorXcd solution = rhs;
    Eigen::MatrixXcd basis(size, restart + 1);
    Eigen::MatrixXcd hessenberg(restart + 1, restart);
    std::vector<double> cosines(static_cast<size_t>(restart));
    std::vector<std::complex<double>> sines(static_cast<size_t>(restart));
    Eigen::VectorXcd rotated(restart + 1);
    double residualNorm = 0;
    for (int cycle = 0; cycle <= maximumCycles; ++cycle) {
        const Eigen::VectorXcd residual = rhs - apply(solution);
        residualNorm = residual.norm();
        if (residualNorm <= tolerance * rhsNorm) {
            return solution;
        }
        if (cycle == maximumCycles) {
            break;
        }
        hessenberg.setZero();
        rotated.setZero();
        rotated(0) = residualNorm;
        basis.col(0) = residual / residualNorm;
        Eigen::Index used = 0;
        for (Eigen::Index column = 0; column < restart; ++column) {
            Eigen::VectorXcd next = apply(basis.col(column));
            for (int pass = 0; pass < 2; ++pass) {
                for (Eigen::Index row = 0; row <= column; ++row) {
                    const std::complex<double> projection = basis.col(row).dot(next);
                    hessenberg(row, column) += projection;
                    next -= projection * basis.col(row);
                }
            }
            const double nextNorm = next.norm();
            for (Eigen::Index row = 0; row < column; ++row) {
                const std::complex<double> upper = hessenberg(row, column);
                const std::complex<double> lower = hessenberg(row + 1, column);
                const size_t index = static_cast<size_t>(row);
                hessenberg(row, column) = cosines[index] * upper + sines[index] * lower;
                hessenberg(row + 1, column) = -std::conj(sines[index]) * upper + cosines[index] * lower;
            }
            const std::complex<double> diagonal = hessenberg(column, column);
            const double diagonalModulus = std::abs(diagonal);
            const double hypotenuse = std::hypot(diagonalModulus, nextNorm);
            const size_t index = static_cast<size_t>(column);
            if (diagonalModulus == 0) {
                cosines[index] = 0;
                sines[index] = 1;
            }
            else {
                cosines[index] = diagonalModulus / hypotenuse;
                sines[index] = diagonal / diagonalModulus * nextNorm / hypotenuse;
            }
            hessenberg(column, column) = cosines[index] * diagonal + sines[index] * nextNorm;
            rotated(column + 1) = -std::conj(sines[index]) * rotated(column);
            rotated(column) = cosines[index] * rotated(column);
            used = column + 1;
            if (!(nextNorm > 0) || std::abs(rotated(column + 1)) <= tolerance * rhsNorm) {
                break;
            }
            basis.col(column + 1) = next / nextNorm;
        }
        const Eigen::VectorXcd step = hessenberg.topLeftCorner(used, used).triangularView<Eigen::Upper>().solve(rotated.head(used));
        solution += basis.leftCols(used) * step;
    }
    throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, context + ": the iterative solve did not reach a relative residual of " +
                               std::to_string(tolerance) + " (" + std::to_string(residualNorm / rhsNorm) + " after " + std::to_string(maximumCycles) + " restarts)");
}

// ABT #1645: the Binns-Lawrenson field of a uniform current over the rectangle |x'| < a, |y'| < b, evaluated fast and
// to the same numbers (relative differences ~1e-9 and below). Two exact rewrites of the closed form, no new physics:
//  - Near the rectangle, the corner primitives P(u, v) = u ln(u^2 + v^2) / 2 + v atan(u / v) of Hx and P(v, u) of Hy
//    share every logarithm, and atan(v / u) = sign(u v) pi / 2 - atan(u / v): 4 logarithms and 4 arctangents instead
//    of 8 and 8.
//  - Far from it, the multipole series of the same integral. In this kernel's convention a filament I at z0 gives
//    Hy + j Hx = I / (2 pi (z0 - z)); the rectangle is the filament smeared over z0 + zeta, and
//    1 / (D + zeta) = sum_k (-zeta)^k / D^(k+1) with D = z0 - z, so Hy + j Hx = I / (2 pi) sum_k m_k / D^(k+1) with the
//    normalised moments m_k = <zeta^k> over the rectangle (odd ones vanish by symmetry, even ones are real):
//    m_k = sum_{j even} C(k, j) (-1)^(j/2) a^(k-j) b^j / ((k - j + 1)(j + 1)). |m_k| <= rho^k, rho^2 = a^2 + b^2, so
//    cutting after k = 12 at |D| >= 4 rho leaves less than (1/4)^14 * 4/3 = 5e-9 of the filament term.
struct RectangleFieldKernel {
    static constexpr size_t numberMoments = 7;  // k = 0, 2, ..., 12
    double a = 0;
    double b = 0;
    double farRadiusSquared = 0;
    double moments[numberMoments] = {};
    RectangleFieldKernel() = default;
    RectangleFieldKernel(double halfWidth, double halfHeight) : a(halfWidth), b(halfHeight) {
        farRadiusSquared = 16.0 * (a * a + b * b);
        for (size_t index = 0; index < numberMoments; ++index) {
            const int k = 2 * static_cast<int>(index);
            double moment = 0;
            double binomial = 1;  // C(k, j)
            for (int j = 0; j <= k; ++j) {
                if (j > 0) {
                    binomial = binomial * static_cast<double>(k - j + 1) / static_cast<double>(j);
                }
                if (j % 2 != 0) {
                    continue;
                }
                const double sign = (j / 2) % 2 == 0 ? 1.0 : -1.0;
                moment += sign * binomial * std::pow(a, k - j) * std::pow(b, j) / (static_cast<double>(k - j + 1) * static_cast<double>(j + 1));
            }
            moments[index] = moment;
        }
    }
    // (Hx, Hy) at (x, y) relative to the rectangle's centre, for a total current `current`.
    std::pair<double, double> field(double x, double y, double current) const {
        if (x * x + y * y >= farRadiusSquared) {
            // D = z0 - z = -(x + j y).
            const double dRe = -x;
            const double dIm = -y;
            const double dNormSquared = dRe * dRe + dIm * dIm;
            const double inverseRe = dRe / dNormSquared;  // 1 / D
            const double inverseIm = -dIm / dNormSquared;
            const double inverseSquaredRe = inverseRe * inverseRe - inverseIm * inverseIm;  // 1 / D^2
            const double inverseSquaredIm = 2 * inverseRe * inverseIm;
            double termRe = inverseRe;  // 1 / D^(k+1)
            double termIm = inverseIm;
            double sumRe = 0;
            double sumIm = 0;
            for (size_t index = 0; index < numberMoments; ++index) {
                sumRe += moments[index] * termRe;
                sumIm += moments[index] * termIm;
                const double nextRe = termRe * inverseSquaredRe - termIm * inverseSquaredIm;
                termIm = termRe * inverseSquaredIm + termIm * inverseSquaredRe;
                termRe = nextRe;
            }
            const double prefactor = current / (2.0 * std::numbers::pi);
            return {prefactor * sumIm, prefactor * sumRe};
        }
        const double us[2] = {x - a, x + a};
        const double vs[2] = {y - b, y + b};
        // One corner's signed (P(u, v), P(v, u)), as in the direct form; on an axis the arctangent terms are zero. A function
        // of its own, not the body of a loop over the corners: optimising that loop, MSVC 19.52 drops the u atan(v / u) term of
        // Hy at every point (ABT #1098: the foil transformer's F_R read 1.207 on Windows, 1.880 elsewhere).
        auto corner = [](double u, double v, double cornerSign) {
            const double squaredRadius = u * u + v * v;
            const double logarithm = squaredRadius > 0 ? log(squaredRadius) : 0.0;
            if (u == 0 || v == 0) {
                return std::pair<double, double>{cornerSign * 0.5 * u * logarithm, cornerSign * 0.5 * v * logarithm};
            }
            const double arctangentUOverV = atan(u / v);
            const double arctangentVOverU = std::copysign(std::numbers::pi / 2, u * v) - arctangentUOverV;
            return std::pair<double, double>{cornerSign * (0.5 * u * logarithm + v * arctangentUOverV), cornerSign * (0.5 * v * logarithm + u * arctangentVOverU)};
        };
        const auto [x00, y00] = corner(us[0], vs[0], 1.0);
        const auto [x01, y01] = corner(us[0], vs[1], -1.0);
        const auto [x10, y10] = corner(us[1], vs[0], -1.0);
        const auto [x11, y11] = corner(us[1], vs[1], 1.0);
        const double sumX = x00 + x01 + x10 + x11;
        const double sumY = y00 + y01 + y10 + y11;
        const double currentDensityOver2Pi = current / (4.0 * a * b) / (2.0 * std::numbers::pi);
        return {currentDensityOver2Pi * sumX, -currentDensityOver2Pi * sumY};
    }
};

// The field of the screened width-cell model's sources (FlatCellSource) at the induced points, as two operators (Hx and
// Hy): rows the induced points that take a field, columns per cell its field-frame current (column c) and the D of its
// face sheets (column cells + c), each per unit of that unknown.
struct FlatCellFieldOperator {
    std::vector<std::optional<size_t>> rowPerInducedPoint;
    HierarchicalMatrix fieldX;
    HierarchicalMatrix fieldY;
    std::vector<size_t> flatIndexPerCell;
    std::vector<size_t> cellIndexPerCell;
    size_t stored_values() const { return fieldX.stored_values() + fieldY.stored_values(); }
};
// Defined with the parallel current split, which solves the same sources. skipPoint: points that take no field.
std::shared_ptr<const FlatCellFieldOperator> build_flat_cell_field_operator(const ParallelCurrentSplit& split, const std::vector<Turn>& turns,
                                                                            std::vector<Wire>& wirePerWinding, const std::vector<size_t>& windingPerTurn, Core& core,
                                                                            const std::vector<FieldPoint>& inducedPoints, const std::vector<bool>& skipPoint,
                                                                            const std::optional<AxisymmetricWindow>& axisymmetricWindow);

} // namespace

std::vector<uint32_t> strips_between(const std::vector<ScreeningStrip>& strips, double sourceX, double sourceY, double pointX, double pointY,
                                     std::optional<int64_t> excludedSourceTurn, std::optional<int64_t> excludedInducedTurn) {
    // Scratch reused between calls: this runs once per source-point pair.
    thread_local std::vector<std::pair<double, uint32_t>> crossings;
    crossings.clear();
    for (uint32_t stripIndex = 0; stripIndex < strips.size(); ++stripIndex) {
        const auto& strip = strips[stripIndex];
        if ((excludedSourceTurn && strip.turnIndex == excludedSourceTurn.value()) || (excludedInducedTurn && strip.turnIndex == excludedInducedTurn.value())) {
            continue;
        }
        // Signed distances of source and point from the strip's plane: strictly on opposite sides.
        const double sourceDistance = (sourceX - strip.centreX) * strip.normalX + (sourceY - strip.centreY) * strip.normalY;
        const double pointDistance = (pointX - strip.centreX) * strip.normalX + (pointY - strip.centreY) * strip.normalY;
        if (!(sourceDistance * pointDistance < 0)) {
            continue;
        }
        const double fraction = sourceDistance / (sourceDistance - pointDistance);
        const double crossingX = sourceX + fraction * (pointX - sourceX);
        const double crossingY = sourceY + fraction * (pointY - sourceY);
        const double along = (crossingX - strip.centreX) * strip.tangentX + (crossingY - strip.centreY) * strip.tangentY;
        if (!(std::abs(along) < strip.width / 2)) {
            continue;
        }
        crossings.emplace_back(fraction, stripIndex);
    }
    std::sort(crossings.begin(), crossings.end());
    std::vector<uint32_t> result;
    result.reserve(crossings.size());
    for (const auto& crossing : crossings) {
        result.push_back(crossing.second);
    }
    return result;
}

namespace {

// ABT #1645: add a unit field that crosses `strips` to its group (same winding, same strips in the same order).
void add_screened(std::vector<ScreenedFieldSum>& sums, size_t windingIndex, std::vector<uint32_t>&& strips, double fieldX, double fieldY) {
    for (auto& sum : sums) {
        if (sum.windingIndex == windingIndex && sum.strips == strips) {
            sum.fieldX += fieldX;
            sum.fieldY += fieldY;
            return;
        }
    }
    sums.push_back({windingIndex, std::move(strips), fieldX, fieldY});
}

// ABT #1645: the screened group's field after its strips, each transmitting its normal component by its T, in
// order from the source; returns the complex (Hx, Hy) per unit source current.
std::pair<std::complex<double>, std::complex<double>> transmit_through_strips(const ScreenedFieldSum& sum, const std::vector<ScreeningStrip>& strips,
                                                                              const std::vector<std::complex<double>>& transmissionPerStrip) {
    std::complex<double> fieldX = sum.fieldX;
    std::complex<double> fieldY = sum.fieldY;
    for (auto stripIndex : sum.strips) {
        const auto& strip = strips[stripIndex];
        const std::complex<double> normalChange = (fieldX * strip.normalX + fieldY * strip.normalY) * (transmissionPerStrip[stripIndex] - 1.0);
        fieldX += normalChange * strip.normalX;
        fieldY += normalChange * strip.normalY;
    }
    return {fieldX, fieldY};
}

} // namespace


namespace {
std::atomic<size_t> splitOperatorsCacheGeneration{0};  // clear_split_operators_cache() moves it on; the cache empties at its next lookup
std::atomic<size_t> splitOperatorsCacheHits{0};
std::atomic<size_t> splitOperatorsCacheMisses{0};

// What the operators of a split are kept by (never what they are found by): the design they belong to, and whether they
// were solved with its conductors at the operating point's ambient, where every operating point's loss loop starts. A
// solve at a temperature the losses drove the winding to (ABT #3998) is seldom asked for again.
struct OperatorUse {
    uint64_t design = 0;
    bool atAmbient = true;
};

uint64_t design_of(const std::vector<Turn>& turns) {
    uint64_t hash = turns.size();
    for (const auto& turn : turns) {
        for (double coordinate : turn.get_coordinates()) {
            uint64_t bits;
            std::memcpy(&bits, &coordinate, sizeof(bits));
            hash = (hash ^ bits) * 0x9E3779B97F4A7C15ull;
            hash ^= hash >> 32;
        }
    }
    return hash;
}

// Operators built from a key, shared by every thread (ABT #3691, #4191): looked up by the whole key, compared bit for bit;
// an entry never changes once stored, and a reader holds it. At most `maximumValues` in all. To make room the least
// recently used entry goes first: of the other designs', then of this design's solved off ambient, then of the rest. Dropped
// in plain order of use, the hot solve of one operating point threw out the ambient operators the next one starts from.
// clear_split_operators_cache() empties it.
template <typename Value>
class OperatorCache {
  public:
    explicit OperatorCache(size_t maximumValues) : _maximumValues(maximumValues) {}

    std::shared_ptr<const Value> find(const std::vector<double>& key) {
        std::lock_guard<std::mutex> lock(_mutex);
        return find_locked(key);
    }

    void keep(std::vector<double> key, std::shared_ptr<const Value> value, size_t values, const OperatorUse& use) {
        if (values > _maximumValues) {
            return;
        }
        std::lock_guard<std::mutex> lock(_mutex);
        if (find_locked(key)) {
            return;  // another thread built the same operators meanwhile
        }
        while (!_entries.empty() && _values + values > _maximumValues) {
            auto victim = _entries.end();
            int victimRank = -1;
            for (auto entry = _entries.end(); entry != _entries.begin();) {
                --entry;  // from the least recently used
                const int rank = entry->use.design != use.design ? 2 : (entry->use.atAmbient ? 0 : 1);
                if (rank > victimRank) {
                    victim = entry;
                    victimRank = rank;
                }
            }
            _values -= victim->values;
            _entries.erase(victim);
        }
        _entries.push_front({std::move(key), std::move(value), values, use});
        _values += values;
    }

  private:
    struct Entry {
        std::vector<double> key;
        std::shared_ptr<const Value> value;
        size_t values;
        OperatorUse use;
    };
    std::shared_ptr<const Value> find_locked(const std::vector<double>& key) {
        if (const size_t generation = splitOperatorsCacheGeneration.load(); _generation != generation) {
            _entries.clear();
            _values = 0;
            _generation = generation;
        }
        for (auto entry = _entries.begin(); entry != _entries.end(); ++entry) {
            if (entry->key.size() == key.size() && std::memcmp(entry->key.data(), key.data(), key.size() * sizeof(double)) == 0) {
                _entries.splice(_entries.begin(), _entries, entry);
                return _entries.front().value;
            }
        }
        return nullptr;
    }

    const size_t _maximumValues;
    std::mutex _mutex;
    std::list<Entry> _entries;  // most recently used first
    size_t _values = 0;
    size_t _generation = 0;
};
}  // namespace

void MagneticField::clear_split_operators_cache() {
    ++splitOperatorsCacheGeneration;
}

MagneticField::SplitOperatorsCacheStatistics MagneticField::get_split_operators_cache_statistics() {
    return {splitOperatorsCacheHits.load(), splitOperatorsCacheMisses.load()};
}

MagneticField::TurnSumsCacheStatistics MagneticField::get_turn_sums_cache_statistics() {
    auto& cache = turn_sums_cache();
    std::lock_guard<std::mutex> lock(cache.mutex);
    return {cache.hits, cache.misses, cache.entries.size(), cache.bytes};
}

void MagneticField::clear_turn_sums_cache() {
    auto& cache = turn_sums_cache();
    std::lock_guard<std::mutex> lock(cache.mutex);
    cache.entries.clear();
    cache.bytes = 0;
    cache.hits = 0;
    cache.misses = 0;
}

SignalDescriptor MagneticField::calculate_magnetic_flux(SignalDescriptor magnetizingCurrent,
                                                          double reluctance,
                                                          double numberTurns,
                                                          double frequency) {
    SignalDescriptor magneticFlux;
    Waveform magneticFluxWaveform;
    std::vector<double> magneticFluxData;
    // Read in place (the getters return copies); a sampled current is compressed into its own record.
    const Waveform& magnetizingCurrentWaveform = mas_access::waveform_ref(magnetizingCurrent).value();
    std::optional<Waveform> compressedWaveform;
    if (Inputs::is_waveform_sampled(magnetizingCurrentWaveform)) {
        // A 128-point axis may be closed ([t0, t0 + T], given that way) as well as sampled and open:
        // the frequency tells them apart, so the flux spans T, not T + dt (ABT #1467).
        compressedWaveform = Inputs::compress_waveform(magnetizingCurrentWaveform, frequency);
    }
    const Waveform& compressedMagnetizingCurrentWaveform = compressedWaveform ? *compressedWaveform : magnetizingCurrentWaveform;

    magneticFluxData.reserve(compressedMagnetizingCurrentWaveform.get_data().size());
    for (auto& datum : compressedMagnetizingCurrentWaveform.get_data()) {
        magneticFluxData.push_back(datum * numberTurns / reluctance);
    }

    if (mas_access::time_ref(compressedMagnetizingCurrentWaveform)) {
        magneticFluxWaveform.set_time(mas_access::time_ref(compressedMagnetizingCurrentWaveform));
    }

    magneticFluxWaveform.get_mutable_data() = std::move(magneticFluxData);
    magneticFlux.set_waveform(std::move(magneticFluxWaveform));
    if (mas_access::harmonics_ref(magnetizingCurrent)) {
        auto harmonics = mas_access::harmonics_ref(magnetizingCurrent).value();
        for (size_t harmonicIndex = 0; harmonicIndex < harmonics.get_amplitudes().size(); ++harmonicIndex) {
            harmonics.get_mutable_amplitudes()[harmonicIndex] *= numberTurns / reluctance;
        }
        magneticFlux.set_harmonics(harmonics);
    }
    return magneticFlux;
}

SignalDescriptor MagneticField::calculate_magnetic_flux_density(const SignalDescriptor& magneticFlux,
                                                                  double area) {
    if (!(area > 0)) {
        // B = flux / area: a zero or missing area turns every sample into inf/NaN,
        // which surfaced far away as "Waveform data contains NaN".
        throw std::invalid_argument("calculate_magnetic_flux_density: effective area must be positive, got " +
                                    std::to_string(area));
    }
    SignalDescriptor magneticFluxDensity;
    Waveform magneticFluxDensityWaveform;
    std::vector<double> magneticFluxDensityData;
    const auto& magneticFluxWaveform = mas_access::waveform_ref(magneticFlux).value();

    if (mas_access::time_ref(magneticFluxWaveform)) {
        magneticFluxDensityWaveform.set_time(mas_access::time_ref(magneticFluxWaveform));
    }

    magneticFluxDensityData.reserve(magneticFluxWaveform.get_data().size());
    for (auto& datum : magneticFluxWaveform.get_data()) {
        magneticFluxDensityData.push_back(datum / area);
    }

    magneticFluxDensityWaveform.get_mutable_data() = std::move(magneticFluxDensityData);
    magneticFluxDensity.set_waveform(magneticFluxDensityWaveform);
    if (mas_access::harmonics_ref(magneticFlux)) {
        auto harmonics = mas_access::harmonics_ref(magneticFlux).value();
        for (size_t harmonicIndex = 0; harmonicIndex < harmonics.get_amplitudes().size(); ++harmonicIndex) {
            harmonics.get_mutable_amplitudes()[harmonicIndex] /= area;
        }
        magneticFluxDensity.set_harmonics(harmonics);
    }
    magneticFluxDensity.set_processed(
        Inputs::calculate_basic_processed_data(magneticFluxDensityWaveform));

    return magneticFluxDensity;
}

SignalDescriptor MagneticField::calculate_magnetic_field_strength(const SignalDescriptor& magneticFluxDensity,
                                                                    double initialPermeability) {
    SignalDescriptor magneticFieldStrength;
    Waveform magneticFieldStrengthWaveform;
    std::vector<double> magneticFieldStrengthData;
    auto constants = Constants();
    const auto& magneticFluxDensityWaveform = mas_access::waveform_ref(magneticFluxDensity).value();

    if (mas_access::time_ref(magneticFluxDensityWaveform)) {
        magneticFieldStrengthWaveform.set_time(mas_access::time_ref(magneticFluxDensityWaveform));
    }

    for (auto& datum : magneticFluxDensityWaveform.get_data()) {
        magneticFieldStrengthData.push_back(datum / (initialPermeability * constants.vacuumPermeability));
    }

    magneticFieldStrengthWaveform.set_data(magneticFieldStrengthData);
    magneticFieldStrength.set_waveform(magneticFieldStrengthWaveform);
    if (mas_access::harmonics_ref(magneticFluxDensity)) {
        auto harmonics = mas_access::harmonics_ref(magneticFluxDensity).value();
        for (size_t harmonicIndex = 0; harmonicIndex < harmonics.get_amplitudes().size(); ++harmonicIndex) {
            harmonics.get_mutable_amplitudes()[harmonicIndex] /= (initialPermeability * constants.vacuumPermeability);
        }
        magneticFieldStrength.set_harmonics(harmonics);
    }
    magneticFieldStrength.set_processed(
        Inputs::calculate_basic_processed_data(magneticFieldStrengthWaveform));

    return magneticFieldStrength;
}

std::shared_ptr<MagneticFieldStrengthModel> MagneticField::factory(MagneticFieldStrengthModels modelName) {
    if (modelName == MagneticFieldStrengthModels::BINNS_LAWRENSON) {
        return std::make_shared<MagneticFieldStrengthBinnsLawrensonModel>();
    }
    else if (modelName == MagneticFieldStrengthModels::LAMMERANER) {
        return std::make_shared<MagneticFieldStrengthLammeranerModel>();
    }
    else if (modelName == MagneticFieldStrengthModels::WANG) {
        // Retired 2026-11-09 (Alf): its edge formulas gave every other conductor a field term that does not fall off with
        // distance, so neighbouring parallel traces read far too much (16 stacked traces, fringing off: 37.7 against
        // ALBACH's 2.3).
        throw ModelNotAvailableException("The WANG field model was retired: its edge formulas gave every other conductor a field that does not "
                                         "fall off with distance. Use BINNS_LAWRENSON; the WANG proximity model runs on any field");
    }
    else if (modelName == MagneticFieldStrengthModels::ALBACH) {
        return std::make_shared<MagneticFieldStrengthAlbach2DModel>();
    }
    else if (modelName == MagneticFieldStrengthModels::DOWELL) {
        return std::make_shared<MagneticFieldStrengthDowellModel>();
    }
    else if (modelName == MagneticFieldStrengthModels::IMAGED_MMF_SHEETS) {
        return std::make_shared<MagneticFieldStrengthImagedMmfSheetsModel>();
    }
    else
        throw ModelNotAvailableException("Unknown Magnetic Field Strength model, available options are: {BINNS_LAWRENSON, LAMMERANER, WANG, ALBACH, DOWELL, IMAGED_MMF_SHEETS}");
}

std::shared_ptr<MagneticFieldStrengthFringingEffectModel> MagneticField::factory(MagneticFieldStrengthFringingEffectModels modelName) {
    if (modelName == MagneticFieldStrengthFringingEffectModels::ALBACH) {
        return std::make_shared<MagneticFieldStrengthAlbachModel>();
    }
    else if (modelName == MagneticFieldStrengthFringingEffectModels::ROSHEN) {
        return std::make_shared<MagneticFieldStrengthRoshenModel>();
    }
    else if (modelName == MagneticFieldStrengthFringingEffectModels::SULLIVAN) {
        return std::make_shared<MagneticFieldStrengthSullivanModel>();
    }
    else if (modelName == MagneticFieldStrengthFringingEffectModels::MMF_BOUNDARY) {
        return std::make_shared<MagneticFieldStrengthMmfBoundaryModel>();
    }
    else
        throw ModelNotAvailableException("Unknown Magnetic Field Strength Fringing Effect model, available options are: {ALBACH, ROSHEN, SULLIVAN, MMF_BOUNDARY}");
}

std::shared_ptr<MagneticFieldStrengthModel> MagneticField::factory() {
    auto defaults = Defaults();
    return factory(defaults.magneticFieldStrengthModelDefault);
}

bool is_inside_inducing_turns(FieldPoint inducingFieldPoint, FieldPoint inducedFieldPoint, Wire* inducingWire) {
    double distanceX = fabs(inducingFieldPoint.get_point()[0] - inducedFieldPoint.get_point()[0]);
    double distanceY = fabs(inducingFieldPoint.get_point()[1] - inducedFieldPoint.get_point()[1]);
    if (inducingWire->get_type() == WireType::ROUND || inducingWire->get_type() == WireType::LITZ) {
        if (hypot(distanceX, distanceY) < inducingWire->get_maximum_outer_width() / 2) {
            return true;
        }
    }
    else {
        if (distanceX < inducingWire->get_maximum_outer_width() / 2 && distanceY < inducingWire->get_maximum_outer_height() / 2) {
            return true;
        }
    }

    return false;
}


bool is_inside_turns(std::vector<Turn> turns, FieldPoint inducedFieldPoint, std::vector<Wire> wires, Magnetic magnetic) {
    for (auto turn : turns) {
        auto windingIndex = magnetic.get_mutable_coil().get_winding_index_by_name(turn.get_winding());
        double distanceX = fabs(turn.get_coordinates()[0] - inducedFieldPoint.get_point()[0]);
        double distanceY = fabs(turn.get_coordinates()[1] - inducedFieldPoint.get_point()[1]);
        if (wires[windingIndex].get_type() == WireType::ROUND || wires[windingIndex].get_type() == WireType::LITZ) {
            if (hypot(distanceX, distanceY) < wires[windingIndex].get_maximum_outer_width() / 2) {
                return true;
            }
        }
        else {
            if (distanceX < wires[windingIndex].get_maximum_outer_width() / 2 && distanceY < wires[windingIndex].get_maximum_outer_height() / 2) {
                return true;
            }
        }
    }

    return false;
}

bool is_inside_core(const FieldPoint& inducedFieldPoint, double coreColumnWidth, double coreWidth, CoreShapeFamily coreShapeFamily) {
    if (coreShapeFamily != CoreShapeFamily::T) {
        return false;
    }
    double radius = sqrt(pow(inducedFieldPoint.get_point()[0], 2) + pow(inducedFieldPoint.get_point()[1], 2));

    if (radius * 1.05 > coreWidth / 2) {
        return false;
    }
    if (radius * 0.95 < (coreWidth / 2 - coreColumnWidth)) {
        return false;
    }
    return true;
}

// A rod's flux leaves it through its end faces (Alf 2026-11-15): the rod is modelled as carrying the magnetic charge
// +Q on its top end face and -Q on its bottom one, uniform over each annulus (bore to diameter), with Q = Phi / mu_0 and
// Phi = L I / N the flux of the magnetizing ampere-turns through MKF's rod inductance. This is the field of those two
// charges, per unit Q, at (x, y) of the turn plane: y along the rod axis, |x| the distance from it (a solid of
// revolution, so the point's own sign of x carries the radial component's).
namespace {
// A ring of unit magnetic charge (H = q / (4 pi d^2)) of radius R at axial z0, at (r, z): closed form in the complete
// elliptic integrals of modulus k = sqrt(4 R r / ((R + r)^2 + dz^2)).
std::pair<double, double> ring_charge_field(double ringRadius, double ringZ, double r, double z) {
    const double dz = z - ringZ;
    const double sumSquared = (ringRadius + r) * (ringRadius + r) + dz * dz;
    const double differenceSquared = (ringRadius - r) * (ringRadius - r) + dz * dz;
    if (!(differenceSquared > 0)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Rod end field: the point lies on a charge ring");
    }
    const double root = std::sqrt(sumSquared);
    const double k = std::sqrt(4 * ringRadius * r / sumSquared);
    const double ellipticK = std::comp_ellint_1(k);
    const double ellipticE = std::comp_ellint_2(k);
    const double piSquared = std::numbers::pi * std::numbers::pi;
    const double fieldZ = dz * ellipticE / (2 * piSquared * differenceSquared * root);
    const double fieldR = r > 0 ? (ellipticK - (ringRadius * ringRadius - r * r + dz * dz) / differenceSquared * ellipticE) / (4 * piSquared * r * root) : 0.0;
    return {fieldR, fieldZ};
}

struct RodGeometry {
    double radius;
    double boreRadius;
    double halfLength;
};

std::pair<double, double> rod_end_field_per_charge(const RodGeometry& rod, double x, double y) {
    // Each end annulus as rings at the midpoints of equal radial steps, every ring carrying its area's share.
    constexpr int ringsPerFace = 32;
    const double step = (rod.radius - rod.boreRadius) / ringsPerFace;
    const double faceArea = rod.radius * rod.radius - rod.boreRadius * rod.boreRadius;
    const double r = std::abs(x);
    double fieldR = 0;
    double fieldZ = 0;
    for (int ringIndex = 0; ringIndex < ringsPerFace; ++ringIndex) {
        const double ringRadius = rod.boreRadius + (ringIndex + 0.5) * step;
        const double share = 2 * ringRadius * step / faceArea;
        auto [topR, topZ] = ring_charge_field(ringRadius, rod.halfLength, r, y);
        auto [bottomR, bottomZ] = ring_charge_field(ringRadius, -rod.halfLength, r, y);
        fieldR += share * (topR - bottomR);
        fieldZ += share * (topZ - bottomZ);
    }
    return {x < 0 ? -fieldR : fieldR, fieldZ};
}
} // namespace

// Field strength in the gap per ampere-turn of MMF at this frequency: B = MMF / (R_core A_e),
// H_gap = B / mu_0, with the core reluctance at the material's initial permeability at that
// frequency. Used for a single winding, whose current IS the magnetizing current (ABT #1463).
double get_magnetic_field_strength_gap_per_ampere_turn(Magnetic& magnetic, double frequency) {
    auto reluctanceModel = OpenMagnetics::ReluctanceModel::factory();
    OpenMagnetics::InitialPermeability initial_permeability;
    double initialPermeability = initial_permeability.get_initial_permeability(magnetic.get_mutable_core().resolve_material(), std::nullopt, std::nullopt, frequency);
    double reluctance = reluctanceModel->get_core_reluctance(magnetic.get_core(), initialPermeability).get_core_reluctance();
    double effectiveArea = magnetic.get_core().get_processed_description()->get_effective_parameters().get_effective_area();
    if (!(reluctance > 0) || !(effectiveArea > 0)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Gap field: core reluctance " + std::to_string(reluctance) +
                                   " H^-1 and effective area " + std::to_string(effectiveArea) + " m2 must both be positive");
    }
    return 1.0 / (reluctance * effectiveArea * Constants().vacuumPermeability);
}

namespace {
// A ring about the post's axis seen from a section point (x, y): x is the radius, so a point at x < 0 is the same ring
// read from the other side of the axis (H_r changes sign with the direction of x). On the axis H_r = 0.
std::pair<double, double> axisymmetric_ring_field(double current, double ringRadius, double ringHeight, double pointX, double pointY) {
    if (pointX > 0) {
        return AxisymmetricWindow::ring_field(current, ringRadius, ringHeight, pointX, pointY);
    }
    if (pointX < 0) {
        auto [fieldR, fieldZ] = AxisymmetricWindow::ring_field(current, ringRadius, ringHeight, -pointX, pointY);
        return {-fieldR, fieldZ};
    }
    const double dz = pointY - ringHeight;
    const double distanceSquared = ringRadius * ringRadius + dz * dz;
    return {0.0, current * ringRadius * ringRadius / (2 * distanceSquared * std::sqrt(distanceSquared))};
}

// The ring dipole of a round turn's eddy reaction (AxisymmetricWindow::ring_dipole_kernel), on either side of the axis and on it.
std::array<double, 4> axisymmetric_ring_dipole_kernel(double ringRadius, double ringHeight, double pointX, double pointY) {
    if (pointX > 0) {
        return AxisymmetricWindow::ring_dipole_kernel(ringRadius, ringHeight, pointX, pointY);
    }
    if (pointX < 0) {
        const auto kernel = AxisymmetricWindow::ring_dipole_kernel(ringRadius, ringHeight, -pointX, pointY);
        return {-kernel[0], -kernel[1], kernel[2], kernel[3]};
    }
    // The loop formula of axisymmetric_ring_field, differentiated by the ring's position.
    const double dz = pointY - ringHeight;
    const double squared = ringRadius * ringRadius + dz * dz;
    const double scale = std::numbers::pi * ringRadius / (squared * squared * std::sqrt(squared));
    return {0.0, 0.0, -3 * ringRadius * dz * scale, (2 * dz * dz - ringRadius * ringRadius) * scale};
}

// A flat conductor in a round-post window: its planar rectangle's exact field plus this, the ring's curvature part at
// its centre (the ring minus MKF's planar line current there), read no closer than minimumDistance.
std::pair<double, double> axisymmetric_curvature_field(double current, double ringRadius, double ringHeight, double pointX, double pointY, double minimumDistance) {
    if (pointX > 0) {
        return AxisymmetricWindow::ring_minus_line_field(current, ringRadius, ringHeight, pointX, pointY, minimumDistance);
    }
    auto [ringX, ringY] = axisymmetric_ring_field(current, ringRadius, ringHeight, pointX, pointY);
    const double distanceX = ringRadius - pointX;
    const double distanceY = ringHeight - pointY;
    const double divisor = 2 * std::numbers::pi * (distanceX * distanceX + distanceY * distanceY);
    return {ringX + current * distanceY / divisor, ringY - current * distanceX / divisor};
}

// A rectangle's current as rings, for a round-post window's wall mismatch: four Gauss-Legendre points along its longer
// side (its curvature part is smooth on the scale of the wall correction).
void add_rectangle_to_wall_mismatch(const AxisymmetricWindow& window, AxisymmetricWindow::WallMismatch& mismatch, double current, double centreX, double centreY,
                                    double halfWidth, double halfHeight) {
    static constexpr double nodes[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
    static constexpr double weights[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
    const bool alongX = halfWidth >= halfHeight;
    for (size_t node = 0; node < 4; ++node) {
        const double x = centreX + (alongX ? halfWidth * nodes[node] : 0.0);
        const double y = centreY + (alongX ? 0.0 : halfHeight * nodes[node]);
        window.add_ring(mismatch, current * 0.5 * weights[node], x, y);
    }
}
}  // namespace

// A flat conductor's whole curvature part (ABT #3634): the ring minus the planar line, summed over the rectangle cut
// into pieces no longer than a tenth of its radius, each read no closer than its own half diagonal. One reading at the
// centre, no closer than the whole half diagonal, was 5-35 % off beside a foil 2-8 mm tall at r = 4.7 mm, and moved a
// point past the axis beside a taller one. Pieces of r/10 read the exact integral to about 0.3 %.
std::pair<double, double> axisymmetric_rectangle_curvature_field(double current, double ringRadius, double ringHeight, double halfWidth,
                                                                 double halfHeight, double angle, double pointX, double pointY) {
    const double cosine = std::cos(angle);
    const double sine = std::sin(angle);
    const double radialHalfExtent = std::abs(halfWidth * cosine) + std::abs(halfHeight * sine);
    if (!(ringRadius > radialHalfExtent)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Axisymmetric window: a conductor reaching " +
                                   std::to_string(radialHalfExtent) + " m to each side of r = " + std::to_string(ringRadius) +
                                   " m reaches the axis");
    }
    constexpr double pieceHalfLengthPerRadius = 0.05;
    const size_t piecesAcross = static_cast<size_t>(std::ceil(halfWidth / (pieceHalfLengthPerRadius * ringRadius)));
    const size_t piecesAlong = static_cast<size_t>(std::ceil(halfHeight / (pieceHalfLengthPerRadius * ringRadius)));
    const double pieceHalfWidth = halfWidth / static_cast<double>(piecesAcross);
    const double pieceHalfHeight = halfHeight / static_cast<double>(piecesAlong);
    const double pieceCurrent = current / static_cast<double>(piecesAcross * piecesAlong);
    const double pieceHalfDiagonal = std::hypot(pieceHalfWidth, pieceHalfHeight);
    double fieldX = 0;
    double fieldY = 0;
    for (size_t across = 0; across < piecesAcross; ++across) {
        const double u = -halfWidth + pieceHalfWidth * static_cast<double>(2 * across + 1);
        for (size_t along = 0; along < piecesAlong; ++along) {
            const double v = -halfHeight + pieceHalfHeight * static_cast<double>(2 * along + 1);
            auto [pieceX, pieceY] = axisymmetric_curvature_field(pieceCurrent, ringRadius + u * cosine - v * sine, ringHeight + u * sine + v * cosine,
                                                                 pointX, pointY, pieceHalfDiagonal);
            fieldX += pieceX;
            fieldY += pieceY;
        }
    }
    return {fieldX, fieldY};
}

// ABT #1304: field of a uniform current sheet on the segment start -> end, total current `current` per unit depth, in
// the sign convention of the Binns-Lawrenson filament kernel (Hx = -I dy / (2 pi r^2), dy = source - point). With u, v
// the point's coordinates along and normal to the segment (length L, tangent t, normal n = (-t_y, t_x)):
//     H = I / (2 pi L) * [ theta t - 1/2 ln((u^2 + v^2) / ((u - L)^2 + v^2)) n ],
// theta the angle the segment subtends at the point, signed with v (atan2 form: exact across the sheet, where theta
// jumps by 2 pi and H_t by I / L). It does not depend on the segment's orientation, so lattice images may mirror it.
std::pair<double, double> MagneticFieldStrengthMmfBoundaryModel::calculate_sheet_field(const WindowWallSheet& sheet, double current, double pointX, double pointY) {
    const double segmentX = sheet.end[0] - sheet.start[0];
    const double segmentY = sheet.end[1] - sheet.start[1];
    const double length = hypot(segmentX, segmentY);
    if (!(length > 0)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Neutral window field: zero-length wall sheet");
    }
    const double tangentX = segmentX / length;
    const double tangentY = segmentY / length;
    const double normalX = -tangentY;
    const double normalY = tangentX;
    const double relativeX = pointX - sheet.start[0];
    const double relativeY = pointY - sheet.start[1];
    const double u = relativeX * tangentX + relativeY * tangentY;
    const double v = relativeX * normalX + relativeY * normalY;
    const double theta = atan2(v * length, u * (u - length) + v * v);
    const double squaredDistanceStart = u * u + v * v;
    const double squaredDistanceEnd = (u - length) * (u - length) + v * v;
    if (!(squaredDistanceStart > 0) || !(squaredDistanceEnd > 0)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Neutral window field: field point on a wall sheet's end");
    }
    const double logTerm = 0.5 * log(squaredDistanceStart / squaredDistanceEnd);
    const double prefactor = current / (2 * std::numbers::pi * length);
    return {prefactor * (theta * tangentX - logTerm * normalX), prefactor * (theta * tangentY - logTerm * normalY)};
}


void MagneticFieldStrengthMmfBoundaryModel::setup_window_boundary(Magnetic magnetic, std::optional<OperatingPoint> operatingPoint) {
    _axisymmetricWindow.reset();
    {
        auto core = magnetic.get_core();
        if (!core.get_processed_description()) {
            core.process_data();
            magnetic.set_core(core);
        }
        if (AxisymmetricWindow::applies(core, magnetic.get_coil())) {
            // The round-post window (AxisymmetricWindow::wall_sources): the walls' MMF is the correction's boundary data.
            _axisymmetricWindow = AxisymmetricWindow::from_core(core);
            _axisymmetricWallSources = _axisymmetricWindow->wall_sources(CoilMesher::generate_window_wall_sheet_sources(magnetic, operatingPoint));
            _sheets.clear();
            _sheetMultipoles.clear();
            _isSetUp = true;
            return;
        }
    }
    _sheets = CoilMesher::generate_window_wall_sheets(magnetic, operatingPoint);
    _multiWindow = false;
    _regions.clear();
    if (magnetic.get_core().get_processed_description() && magnetic.get_core().get_processed_description()->get_winding_windows().size() > 1) {
        _multiWindow = true;
        _regions = CoilMesher::window_regions(magnetic.get_core());
        _numberWindings = magnetic.get_coil().get_functional_description().size();
        _returnedCurrentPerWindowPerWinding.assign(_regions.size(), std::vector<double>(_numberWindings, 0.0));
        for (const auto& source : CoilMesher::generate_window_wall_sheet_sources(magnetic, operatingPoint)) {
            _returnedCurrentPerWindowPerWinding[source.window][source.winding.value()] -= source.current;
        }
    }
    // ABT #1645: a uniform sheet of length L along the unit tangent t is the filament smeared over zeta = s t,
    // |s| < L / 2, so its normalised moments are m_k = t^k (L / 2)^k / (k + 1) for even k (odd ones vanish), and
    // Hy + j Hx = I / (2 pi) sum_k m_k / D^(k+1), D = centre - point, in the filament convention calculate_sheet_field
    // shares. |m_k| = (L / 2)^k / (k + 1): cut after k = 12 at |D| >= 2 L, the remainder is below 5e-9 of the
    // filament term.
    _sheetMultipoles.clear();
    _sheetMultipoles.reserve(_sheets.size());
    for (const auto& sheet : _sheets) {
        const double segmentX = sheet.end[0] - sheet.start[0];
        const double segmentY = sheet.end[1] - sheet.start[1];
        const double length = hypot(segmentX, segmentY);
        if (!(length > 0)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Neutral window field: zero-length wall sheet");
        }
        SheetMultipole multipole;
        multipole.centreX = 0.5 * (sheet.start[0] + sheet.end[0]);
        multipole.centreY = 0.5 * (sheet.start[1] + sheet.end[1]);
        multipole.farRadiusSquared = 4.0 * length * length;
        const double tangentX = segmentX / length;
        const double tangentY = segmentY / length;
        // (t L / 2)^2, raised step by step.
        const double halfRe = tangentX * length / 2;
        const double halfIm = tangentY * length / 2;
        const double stepRe = halfRe * halfRe - halfIm * halfIm;
        const double stepIm = 2 * halfRe * halfIm;
        double powerRe = 1;
        double powerIm = 0;
        for (size_t index = 0; index < 7; ++index) {
            const double denominator = static_cast<double>(2 * index + 1);
            multipole.momentRe[index] = powerRe / denominator;
            multipole.momentIm[index] = powerIm / denominator;
            const double nextRe = powerRe * stepRe - powerIm * stepIm;
            powerIm = powerRe * stepIm + powerIm * stepRe;
            powerRe = nextRe;
        }
        _sheetMultipoles.push_back(multipole);
    }
    _isSetUp = true;
}

std::pair<double, double> MagneticFieldStrengthMmfBoundaryModel::get_window_boundary_field(double pointX, double pointY, double netAmpereTurns) const {
    if (!_isSetUp) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "MMF_BOUNDARY: get_window_boundary_field called before setup_window_boundary");
    }
    if (_axisymmetricWindow) {
        auto [fieldX, fieldY] = _axisymmetricWindow->wall_field(_axisymmetricWallSources, pointX, pointY);
        return {fieldX * netAmpereTurns, fieldY * netAmpereTurns};
    }
    if (_multiWindow) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "MMF_BOUNDARY on a multi-window core: the walls answer each winding's current (get_window_boundary_field_per_winding), not a net MMF");
    }
    double fieldX = 0;
    double fieldY = 0;
    for (size_t sheetIndex = 0; sheetIndex < _sheets.size(); ++sheetIndex) {
        auto [sheetFieldX, sheetFieldY] = sheet_field(sheetIndex, netAmpereTurns, pointX, pointY);
        fieldX += sheetFieldX;
        fieldY += sheetFieldY;
    }
    return {fieldX, fieldY};
}

std::vector<std::pair<double, double>> MagneticFieldStrengthMmfBoundaryModel::get_window_boundary_field_per_winding(double pointX, double pointY) const {
    if (!_isSetUp || !_multiWindow) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "MMF_BOUNDARY: per-winding wall field asked of a window boundary that is not a multi-window one");
    }
    std::vector<std::pair<double, double>> fieldPerWinding(_numberWindings, {0.0, 0.0});
    const auto window = get_window_of_point(pointX, pointY);
    if (!window) {
        return fieldPerWinding;  // outside every window: no wall answers there (the core's outside has no frame)
    }
    for (size_t sheetIndex = 0; sheetIndex < _sheets.size(); ++sheetIndex) {
        const auto& sheet = _sheets[sheetIndex];
        if (sheet.window != window.value()) {
            continue;
        }
        auto [sheetFieldX, sheetFieldY] = sheet_field(sheetIndex, 1.0, pointX, pointY);
        fieldPerWinding[sheet.winding.value()].first += sheetFieldX;
        fieldPerWinding[sheet.winding.value()].second += sheetFieldY;
    }
    return fieldPerWinding;
}

std::optional<size_t> MagneticFieldStrengthMmfBoundaryModel::get_window_of_point(double pointX, double pointY) const {
    for (size_t regionIndex = 0; regionIndex < _regions.size(); ++regionIndex) {
        if (_regions[regionIndex].contains(pointX, pointY)) {
            return regionIndex;
        }
    }
    return std::nullopt;
}

std::pair<double, double> MagneticFieldStrengthMmfBoundaryModel::sheet_field(size_t sheetIndex, double scale, double pointX, double pointY) const {
    const auto& sheet = _sheets[sheetIndex];
    const auto& multipole = _sheetMultipoles[sheetIndex];
    const double dRe = multipole.centreX - pointX;
    const double dIm = multipole.centreY - pointY;
    const double dNormSquared = dRe * dRe + dIm * dIm;
    if (dNormSquared >= multipole.farRadiusSquared) {
        const double inverseRe = dRe / dNormSquared;
        const double inverseIm = -dIm / dNormSquared;
        const double inverseSquaredRe = inverseRe * inverseRe - inverseIm * inverseIm;
        const double inverseSquaredIm = 2 * inverseRe * inverseIm;
        double termRe = inverseRe;
        double termIm = inverseIm;
        double sumRe = 0;
        double sumIm = 0;
        for (size_t index = 0; index < 7; ++index) {
            sumRe += multipole.momentRe[index] * termRe - multipole.momentIm[index] * termIm;
            sumIm += multipole.momentRe[index] * termIm + multipole.momentIm[index] * termRe;
            const double nextRe = termRe * inverseSquaredRe - termIm * inverseSquaredIm;
            termIm = termRe * inverseSquaredIm + termIm * inverseSquaredRe;
            termRe = nextRe;
        }
        const double prefactor = sheet.current * scale / (2 * std::numbers::pi);
        return {prefactor * sumIm, prefactor * sumRe};
    }
    return calculate_sheet_field(sheet, sheet.current * scale, pointX, pointY);
}

// ABT #1645: a wall sheet is an extended source, so which strips its field crosses depends on the point of the sheet
// it leaves from. Along the sheet that set changes only where the line to the induced point passes a strip's end, or
// where the sheet meets a strip's plane: split there, each piece crosses one fixed set of strips (read at its middle)
// and its field is the exact uniform-sheet field of the piece. No discretisation: the pieces are exact.
namespace {
// The field of a uniform sheet piece, as calculate_sheet_field, through its multipole series beyond 2 lengths (the
// series and cut of setup_window_boundary: below 5e-9 of the filament term).
std::pair<double, double> sheet_piece_field(const WindowWallSheet& piece, double pointX, double pointY) {
    const double segmentX = piece.end[0] - piece.start[0];
    const double segmentY = piece.end[1] - piece.start[1];
    const double length = hypot(segmentX, segmentY);
    const double dRe = 0.5 * (piece.start[0] + piece.end[0]) - pointX;
    const double dIm = 0.5 * (piece.start[1] + piece.end[1]) - pointY;
    const double dNormSquared = dRe * dRe + dIm * dIm;
    if (!(length > 0) || dNormSquared < 4.0 * length * length) {
        return MagneticFieldStrengthMmfBoundaryModel::calculate_sheet_field(piece, piece.current, pointX, pointY);
    }
    const double halfRe = segmentX / 2;
    const double halfIm = segmentY / 2;
    const double stepRe = halfRe * halfRe - halfIm * halfIm;
    const double stepIm = 2 * halfRe * halfIm;
    const double inverseRe = dRe / dNormSquared;
    const double inverseIm = -dIm / dNormSquared;
    const double inverseSquaredRe = inverseRe * inverseRe - inverseIm * inverseIm;
    const double inverseSquaredIm = 2 * inverseRe * inverseIm;
    double powerRe = 1;
    double powerIm = 0;
    double termRe = inverseRe;
    double termIm = inverseIm;
    double sumRe = 0;
    double sumIm = 0;
    for (size_t index = 0; index < 7; ++index) {
        const double denominator = static_cast<double>(2 * index + 1);
        const double momentRe = powerRe / denominator;
        const double momentIm = powerIm / denominator;
        sumRe += momentRe * termRe - momentIm * termIm;
        sumIm += momentRe * termIm + momentIm * termRe;
        const double nextPowerRe = powerRe * stepRe - powerIm * stepIm;
        powerIm = powerRe * stepIm + powerIm * stepRe;
        powerRe = nextPowerRe;
        const double nextTermRe = termRe * inverseSquaredRe - termIm * inverseSquaredIm;
        termIm = termRe * inverseSquaredIm + termIm * inverseSquaredRe;
        termRe = nextTermRe;
    }
    const double prefactor = piece.current / (2 * std::numbers::pi);
    return {prefactor * sumIm, prefactor * sumRe};
}

// ABT #2758: the split wall field (MagneticField::WindowWallField). Distance from an axis-aligned box around the sheet
// to the window rectangle: a lower bound on the sheet's distance, so a sheet is never counted far when it is near.
double sheet_distance_to_window(const WindowWallSheet& sheet, double x0, double x1, double y0, double y1) {
    const double sheetX0 = std::min(sheet.start[0], sheet.end[0]);
    const double sheetX1 = std::max(sheet.start[0], sheet.end[0]);
    const double sheetY0 = std::min(sheet.start[1], sheet.end[1]);
    const double sheetY1 = std::max(sheet.start[1], sheet.end[1]);
    const double gapX = std::max({0.0, sheetX0 - x1, x0 - sheetX1});
    const double gapY = std::max({0.0, sheetY0 - y1, y0 - sheetY1});
    return std::hypot(gapX, gapY);
}

// Chebyshev points of the second kind on [low, high] for a function analytic up to `distance` outside the interval:
// the degree that brings the interpolation error below `tolerance` (Bernstein ellipse rho = t + sqrt(t^2 - 1),
// t = 1 + distance / half-length, error ~ rho^-n).
std::vector<double> chebyshev_nodes(double low, double high, double distance, double tolerance) {
    const double halfLength = (high - low) / 2;
    const double t = 1 + distance / halfLength;
    const double rho = t + std::sqrt(t * t - 1);
    const size_t degree = std::max<size_t>(4, static_cast<size_t>(std::ceil(std::log(1 / tolerance) / std::log(rho))));
    std::vector<double> nodes(degree + 1);
    for (size_t k = 0; k <= degree; ++k) {
        nodes[k] = (low + high) / 2 + halfLength * std::cos(std::numbers::pi * static_cast<double>(k) / static_cast<double>(degree));
    }
    return nodes;
}

// Barycentric weights at `value` for Chebyshev points of the second kind (w_k = (-1)^k, halved at the ends); exactly
// the node's value when `value` is a node.
std::vector<double> chebyshev_barycentric_weights(const std::vector<double>& nodes, double value) {
    const size_t count = nodes.size();
    std::vector<double> weights(count, 0.0);
    for (size_t k = 0; k < count; ++k) {
        if (value == nodes[k]) {
            weights[k] = 1;
            return weights;
        }
    }
    double total = 0;
    for (size_t k = 0; k < count; ++k) {
        double weight = (k % 2 == 0) ? 1.0 : -1.0;
        if (k == 0 || k + 1 == count) {
            weight /= 2;
        }
        weights[k] = weight / (value - nodes[k]);
        total += weights[k];
    }
    for (auto& weight : weights) {
        weight /= total;
    }
    return weights;
}

// The far sheets grouped in boxes for the Chebyshev nodes: a box whose sheets all lie within `radius` of its centre, at
// least radius / farRatio from the window, is one multipole expansion about the centre (in the convention of the
// boundary model: Hy + j Hx = 1 / (2 pi) sum_k G_k / D^(k+1), D = centre - point, G_k = sum over its sheets of
// I <(-zeta)^k>, zeta the offset from the centre averaged over the sheet); |zeta| / |D| <= farRatio, so cutting at
// groupMultipoleTerms leaves farRatio^(terms + 1) of the box's current. A box too close or too small is split; a
// handful of sheets is summed directly.
constexpr size_t groupMultipoleTerms = 24;
constexpr double groupFarRatio = 0.4;
constexpr size_t groupDirectSheets = 4;
constexpr double directSheetCost = 8;  // one sheet summed exactly, against one multipole term, roughly
struct WallSheetGroup {
    std::complex<double> centre;
    std::array<std::complex<double>, groupMultipoleTerms> moments{};
    std::vector<size_t> sheets;  // summed directly when the group is not an expansion
    bool expansion = false;
};

double distance_to_window(double pointX, double pointY, double x0, double x1, double y0, double y1) {
    return std::hypot(std::max({0.0, pointX - x1, x0 - pointX}), std::max({0.0, pointY - y1, y0 - pointY}));
}

// Adds a sheet's multipole moments about `centre` (the convention above) to moments[0 .. groupMultipoleTerms).
void add_sheet_moments(const WindowWallSheet& sheet, std::complex<double> centre, std::complex<double>* moments) {
    const std::complex<double> alpha = -(std::complex<double>(sheet.start[0], sheet.start[1]) - centre);
    const std::complex<double> beta = -(std::complex<double>(sheet.end[0], sheet.end[1]) - centre);
    // <w^k> over the segment from alpha to beta = S_k / (k + 1), S_k = sum_j alpha^j beta^(k - j).
    std::complex<double> sum = 1;
    std::complex<double> alphaPower = 1;
    for (size_t k = 0; k < groupMultipoleTerms; ++k) {
        if (k > 0) {
            alphaPower *= alpha;
            sum = beta * sum + alphaPower;
        }
        moments[k] += sheet.current * sum / static_cast<double>(k + 1);
    }
}

std::pair<double, double> expansion_field(std::complex<double> centre, const std::complex<double>* moments, double pointX, double pointY) {
    const std::complex<double> inverse = 1.0 / (centre - std::complex<double>(pointX, pointY));
    std::complex<double> power = inverse;
    std::complex<double> sum = 0;
    for (size_t k = 0; k < groupMultipoleTerms; ++k) {
        sum += moments[k] * power;
        power *= inverse;
    }
    const double prefactor = 1 / (2 * std::numbers::pi);
    return {prefactor * sum.imag(), prefactor * sum.real()};
}

using NearTreeNode = MagneticField::WindowWallField::NearTreeNode;

int build_near_tree(const std::vector<WindowWallSheet>& sheets, const std::vector<size_t>& indices, double boxX0, double boxX1, double boxY0, double boxY1,
                    double scale, std::vector<NearTreeNode>& tree) {
    NearTreeNode node;
    node.centreX = 0.5 * (boxX0 + boxX1);
    node.centreY = 0.5 * (boxY0 + boxY1);
    const std::complex<double> centre(node.centreX, node.centreY);
    node.moments.assign(groupMultipoleTerms, 0.0);
    for (auto index : indices) {
        node.radius = std::max({node.radius, std::abs(std::complex<double>(sheets[index].start[0], sheets[index].start[1]) - centre),
                                std::abs(std::complex<double>(sheets[index].end[0], sheets[index].end[1]) - centre)});
        add_sheet_moments(sheets[index], centre, node.moments.data());
    }
    const int nodeIndex = static_cast<int>(tree.size());
    const bool smallBox = std::max(boxX1 - boxX0, boxY1 - boxY0) < 1e-9 * scale;
    if (indices.size() <= groupDirectSheets || smallBox) {
        for (auto index : indices) {
            node.sheets.push_back(sheets[index]);
        }
        tree.push_back(std::move(node));
        return nodeIndex;
    }
    tree.push_back(std::move(node));
    std::vector<size_t> low;
    std::vector<size_t> high;
    const bool alongX = (boxX1 - boxX0) >= (boxY1 - boxY0);
    const double cut = alongX ? 0.5 * (boxX0 + boxX1) : 0.5 * (boxY0 + boxY1);
    for (auto index : indices) {
        const double middle = alongX ? 0.5 * (sheets[index].start[0] + sheets[index].end[0]) : 0.5 * (sheets[index].start[1] + sheets[index].end[1]);
        (middle < cut ? low : high).push_back(index);
    }
    int lowIndex = -1;
    int highIndex = -1;
    if (!low.empty()) {
        lowIndex = alongX ? build_near_tree(sheets, low, boxX0, cut, boxY0, boxY1, scale, tree) : build_near_tree(sheets, low, boxX0, boxX1, boxY0, cut, scale, tree);
    }
    if (!high.empty()) {
        highIndex = alongX ? build_near_tree(sheets, high, cut, boxX1, boxY0, boxY1, scale, tree) : build_near_tree(sheets, high, boxX0, boxX1, cut, boxY1, scale, tree);
    }
    tree[nodeIndex].low = lowIndex;
    tree[nodeIndex].high = highIndex;
    return nodeIndex;
}

// The near tree's field at a point, and the work it took (multipole terms, plus directSheetCost per sheet summed exactly).
std::pair<double, double> near_tree_field(const std::vector<NearTreeNode>& tree, double pointX, double pointY, double* work = nullptr) {
    double fieldX = 0;
    double fieldY = 0;
    if (tree.empty()) {
        return {fieldX, fieldY};
    }
    int stack[256];
    size_t depth = 0;
    stack[depth++] = 0;
    while (depth > 0) {
        const auto& node = tree[stack[--depth]];
        const double distance = std::hypot(node.centreX - pointX, node.centreY - pointY);
        if (node.radius <= groupFarRatio * distance) {
            auto [expansionX, expansionY] = expansion_field({node.centreX, node.centreY}, node.moments.data(), pointX, pointY);
            fieldX += expansionX;
            fieldY += expansionY;
            if (work) *work += groupMultipoleTerms;
        }
        else if (node.low < 0 && node.high < 0) {
            for (const auto& sheet : node.sheets) {
                auto [sheetX, sheetY] = sheet_piece_field(sheet, pointX, pointY);
                fieldX += sheetX;
                fieldY += sheetY;
            }
            if (work) *work += directSheetCost * static_cast<double>(node.sheets.size());
        }
        else {
            if (depth + 2 > 256) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR, "Window wall field: the near-sheet tree is deeper than its traversal stack");
            }
            if (node.low >= 0) stack[depth++] = node.low;
            if (node.high >= 0) stack[depth++] = node.high;
        }
    }
    return {fieldX, fieldY};
}

void group_far_sheets(const std::vector<WindowWallSheet>& sheets, std::vector<size_t> indices, double boxX0, double boxX1, double boxY0, double boxY1,
                      double x0, double x1, double y0, double y1, std::vector<WallSheetGroup>& groups) {
    const std::complex<double> centre(0.5 * (boxX0 + boxX1), 0.5 * (boxY0 + boxY1));
    double radius = 0;
    for (auto index : indices) {
        radius = std::max({radius, std::abs(std::complex<double>(sheets[index].start[0], sheets[index].start[1]) - centre),
                           std::abs(std::complex<double>(sheets[index].end[0], sheets[index].end[1]) - centre)});
    }
    const double distance = distance_to_window(centre.real(), centre.imag(), x0, x1, y0, y1);
    const bool smallBox = std::max(boxX1 - boxX0, boxY1 - boxY0) < 1e-9 * std::max(x1 - x0, y1 - y0);
    if (indices.size() <= groupDirectSheets || smallBox || radius <= groupFarRatio * distance) {
        WallSheetGroup group;
        group.centre = centre;
        group.expansion = indices.size() > groupDirectSheets && radius <= groupFarRatio * distance;
        if (group.expansion) {
            for (auto index : indices) {
                add_sheet_moments(sheets[index], centre, group.moments.data());
            }
        }
        else {
            group.sheets = std::move(indices);
        }
        groups.push_back(std::move(group));
        return;
    }
    // Split the box in two across its longer side; each sheet goes with its midpoint.
    std::vector<size_t> low;
    std::vector<size_t> high;
    const bool alongX = (boxX1 - boxX0) >= (boxY1 - boxY0);
    const double cut = alongX ? centre.real() : centre.imag();
    for (auto index : indices) {
        const double middle = alongX ? 0.5 * (sheets[index].start[0] + sheets[index].end[0]) : 0.5 * (sheets[index].start[1] + sheets[index].end[1]);
        (middle < cut ? low : high).push_back(index);
    }
    if (alongX) {
        if (!low.empty()) group_far_sheets(sheets, std::move(low), boxX0, cut, boxY0, boxY1, x0, x1, y0, y1, groups);
        if (!high.empty()) group_far_sheets(sheets, std::move(high), cut, boxX1, boxY0, boxY1, x0, x1, y0, y1, groups);
    }
    else {
        if (!low.empty()) group_far_sheets(sheets, std::move(low), boxX0, boxX1, boxY0, cut, x0, x1, y0, y1, groups);
        if (!high.empty()) group_far_sheets(sheets, std::move(high), boxX0, boxX1, cut, boxY1, x0, x1, y0, y1, groups);
    }
}

std::pair<double, double> group_field(const WallSheetGroup& group, const std::vector<WindowWallSheet>& sheets, double pointX, double pointY) {
    if (!group.expansion) {
        double fieldX = 0;
        double fieldY = 0;
        for (auto index : group.sheets) {
            auto [sheetX, sheetY] = sheet_piece_field(sheets[index], pointX, pointY);
            fieldX += sheetX;
            fieldY += sheetY;
        }
        return {fieldX, fieldY};
    }
    return expansion_field(group.centre, group.moments.data(), pointX, pointY);
}

std::shared_ptr<const MagneticField::WindowWallField> build_window_wall_field(std::vector<WindowWallSheet> sheets, double x0, double x1, double y0, double y1,
                                                                             size_t numberFieldPoints) {
    auto field = std::make_shared<MagneticField::WindowWallField>();
    field->x0 = x0;
    field->x1 = x1;
    field->y0 = y0;
    field->y1 = y1;
    double latticeX0 = x0;
    double latticeX1 = x1;
    double latticeY0 = y0;
    double latticeY1 = y1;
    for (const auto& sheet : sheets) {
        latticeX0 = std::min({latticeX0, sheet.start[0], sheet.end[0]});
        latticeX1 = std::max({latticeX1, sheet.start[0], sheet.end[0]});
        latticeY0 = std::min({latticeY0, sheet.start[1], sheet.end[1]});
        latticeY1 = std::max({latticeY1, sheet.start[1], sheet.end[1]});
    }
    // How near is near is a matter of cost only: the near sheets are summed at every field point, the far ones at every
    // Chebyshev node (fewer nodes the farther they are). Pick the cheapest of a few splits for this grid.
    constexpr double tolerance = 1e-10;
    const double shortSide = std::min(x1 - x0, y1 - y0);
    double bestCost = std::numeric_limits<double>::max();
    std::vector<WallSheetGroup> bestGroups;
    for (double fraction : {0.25, 0.5, 1.0, 2.0}) {
        const double nearDistance = fraction * shortSide;
        std::vector<size_t> nearIndices;
        std::vector<size_t> farIndices;
        for (size_t index = 0; index < sheets.size(); ++index) {
            if (sheet_distance_to_window(sheets[index], x0, x1, y0, y1) < nearDistance) {
                nearIndices.push_back(index);
            }
            else {
                farIndices.push_back(index);
            }
        }
        std::vector<NearTreeNode> nearTree;
        if (!nearIndices.empty()) {
            double nearX0 = x0, nearX1 = x1, nearY0 = y0, nearY1 = y1;
            for (auto index : nearIndices) {
                nearX0 = std::min({nearX0, sheets[index].start[0], sheets[index].end[0]});
                nearX1 = std::max({nearX1, sheets[index].start[0], sheets[index].end[0]});
                nearY0 = std::min({nearY0, sheets[index].start[1], sheets[index].end[1]});
                nearY1 = std::max({nearY1, sheets[index].start[1], sheets[index].end[1]});
            }
            build_near_tree(sheets, nearIndices, nearX0, nearX1, nearY0, nearY1, std::max(x1 - x0, y1 - y0), nearTree);
        }
        // The near tree's work per point, averaged over a 5 x 5 sample of the window.
        double nearWork = 0;
        for (size_t i = 0; i < 5; ++i) {
            for (size_t j = 0; j < 5; ++j) {
                near_tree_field(nearTree, x0 + (x1 - x0) * (0.02 + 0.24 * static_cast<double>(i)), y0 + (y1 - y0) * (0.02 + 0.24 * static_cast<double>(j)), &nearWork);
            }
        }
        nearWork /= 25;
        std::vector<WallSheetGroup> groups;
        if (!farIndices.empty()) {
            group_far_sheets(sheets, std::move(farIndices), latticeX0, latticeX1, latticeY0, latticeY1, x0, x1, y0, y1, groups);
        }
        auto nodeX = chebyshev_nodes(x0, x1, nearDistance, tolerance);
        auto nodeY = chebyshev_nodes(y0, y1, nearDistance, tolerance);
        double costPerNode = 0;
        for (const auto& group : groups) {
            costPerNode += group.expansion ? static_cast<double>(groupMultipoleTerms) : directSheetCost * static_cast<double>(group.sheets.size());
        }
        const double cost = static_cast<double>(nodeX.size() * nodeY.size()) * costPerNode +
                            static_cast<double>(numberFieldPoints) * (nearWork + static_cast<double>(nodeX.size() * nodeY.size()));
        if (cost >= bestCost) {
            continue;
        }
        bestCost = cost;
        field->nearTree = std::move(nearTree);
        field->nodeX = std::move(nodeX);
        field->nodeY = std::move(nodeY);
        bestGroups = std::move(groups);
    }
    const size_t countY = field->nodeY.size();
    field->farFieldX.assign(field->nodeX.size() * countY, 0.0);
    field->farFieldY.assign(field->nodeX.size() * countY, 0.0);
    for (size_t i = 0; i < field->nodeX.size(); ++i) {
        for (size_t j = 0; j < countY; ++j) {
            double sumX = 0;
            double sumY = 0;
            for (const auto& group : bestGroups) {
                auto [groupX, groupY] = group_field(group, sheets, field->nodeX[i], field->nodeY[j]);
                sumX += groupX;
                sumY += groupY;
            }
            field->farFieldX[i * countY + j] = sumX;
            field->farFieldY[i * countY + j] = sumY;
        }
    }
    field->sheets = std::move(sheets);
    return field;
}

std::pair<double, double> evaluate_window_wall_field(const MagneticField::WindowWallField& field, double pointX, double pointY) {
    const double width = field.x1 - field.x0;
    const double height = field.y1 - field.y0;
    if (pointX < field.x0 - 1e-9 * width || pointX > field.x1 + 1e-9 * width || pointY < field.y0 - 1e-9 * height || pointY > field.y1 + 1e-9 * height) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Window wall field: a field point lies outside the core winding window, where the far walls' interpolation does not hold");
    }
    double fieldX = 0;
    double fieldY = 0;
    std::tie(fieldX, fieldY) = near_tree_field(field.nearTree, pointX, pointY);
    const auto weightsX = chebyshev_barycentric_weights(field.nodeX, pointX);
    const auto weightsY = chebyshev_barycentric_weights(field.nodeY, pointY);
    const size_t countY = field.nodeY.size();
    for (size_t i = 0; i < weightsX.size(); ++i) {
        if (weightsX[i] == 0) {
            continue;
        }
        double rowX = 0;
        double rowY = 0;
        for (size_t j = 0; j < countY; ++j) {
            rowX += weightsY[j] * field.farFieldX[i * countY + j];
            rowY += weightsY[j] * field.farFieldY[i * countY + j];
        }
        fieldX += weightsX[i] * rowX;
        fieldY += weightsX[i] * rowY;
    }
    return {fieldX, fieldY};
}
} // namespace

// One wall sheet with strips in the way of (x, y): taken out whole from `field` and put back piece by piece, each piece
// unscreened into `field` or screened into `screened` under `windingIndex` (ABT #1645).
void MagneticFieldStrengthMmfBoundaryModel::screen_sheet(const WindowWallSheet& sheet, double pointX, double pointY, const std::vector<ScreeningStrip>& strips,
                                                         std::optional<int64_t> inducedTurn, size_t windingIndex, double& fieldX, double& fieldY,
                                                         std::vector<ScreenedFieldSum>& screened) {
    std::vector<double> breaks;
        const double startX = sheet.start[0];
        const double startY = sheet.start[1];
        const double segmentX = sheet.end[0] - startX;
        const double segmentY = sheet.end[1] - startY;
        breaks.assign({0.0, 1.0});
        auto add_break = [&breaks](double parameter) {
            if (parameter > 0 && parameter < 1) {
                breaks.push_back(parameter);
            }
        };
        for (const auto& strip : strips) {
            if (inducedTurn && strip.turnIndex == inducedTurn.value()) {
                continue;
            }
            for (double side : {-0.5, 0.5}) {
                // Sheet point Q(s) = start + s segment on the line through the point and the strip's end E:
                // cross(Q - P, E - P) = 0.
                const double rayX = strip.centreX + side * strip.width * strip.tangentX - pointX;
                const double rayY = strip.centreY + side * strip.width * strip.tangentY - pointY;
                const double denominator = segmentX * rayY - segmentY * rayX;
                if (denominator != 0) {
                    add_break(-((startX - pointX) * rayY - (startY - pointY) * rayX) / denominator);
                }
            }
            const double normalSpeed = segmentX * strip.normalX + segmentY * strip.normalY;
            if (normalSpeed != 0) {
                add_break(-((startX - strip.centreX) * strip.normalX + (startY - strip.centreY) * strip.normalY) / normalSpeed);
            }
        }
        std::sort(breaks.begin(), breaks.end());
        if (breaks.size() == 2 && strips_between(strips, startX + 0.5 * segmentX, startY + 0.5 * segmentY, pointX, pointY, std::nullopt, inducedTurn).empty()) {
            return;
        }
        auto [wholeFieldX, wholeFieldY] = sheet_piece_field(sheet, pointX, pointY);
        fieldX -= wholeFieldX;
        fieldY -= wholeFieldY;
        for (size_t pieceIndex = 0; pieceIndex + 1 < breaks.size(); ++pieceIndex) {
            const double from = breaks[pieceIndex];
            const double to = breaks[pieceIndex + 1];
            if (!(to > from)) {
                continue;
            }
            WindowWallSheet piece{{startX + from * segmentX, startY + from * segmentY}, {startX + to * segmentX, startY + to * segmentY}, sheet.current * (to - from)};
            if (piece.start == piece.end) {
                // Two breaks closer than the coordinates resolve: a piece of no length, carrying no current.
                continue;
            }
            const double middle = 0.5 * (from + to);
            auto crossed = strips_between(strips, startX + middle * segmentX, startY + middle * segmentY, pointX, pointY, std::nullopt, inducedTurn);
            auto [pieceFieldX, pieceFieldY] = sheet_piece_field(piece, pointX, pointY);
            if (crossed.empty()) {
                fieldX += pieceFieldX;
                fieldY += pieceFieldY;
            }
            else {
                add_screened(screened, windingIndex, std::move(crossed), pieceFieldX, pieceFieldY);
            }
        }
}

std::vector<std::pair<double, double>> MagneticFieldStrengthMmfBoundaryModel::get_window_boundary_field_screened_per_winding(
        double pointX, double pointY, const std::vector<ScreeningStrip>& strips, std::optional<int64_t> inducedTurn, std::vector<ScreenedFieldSum>& screened) const {
    // Multi-window (ABT #2267): as the net form, per winding: the unscreened part per winding, the screened parts under
    // the winding whose sheet they come from.
    auto fieldPerWinding = get_window_boundary_field_per_winding(pointX, pointY);
    const auto window = get_window_of_point(pointX, pointY);
    if (!window) {
        return fieldPerWinding;
    }
    for (const auto& sheet : _sheets) {
        if (sheet.window != window.value()) {
            continue;
        }
        const size_t windingIndex = sheet.winding.value();
        screen_sheet(sheet, pointX, pointY, strips, inducedTurn, windingIndex, fieldPerWinding[windingIndex].first, fieldPerWinding[windingIndex].second, screened);
    }
    return fieldPerWinding;
}

std::pair<double, double> MagneticFieldStrengthMmfBoundaryModel::get_window_boundary_field_screened(double pointX, double pointY, const std::vector<ScreeningStrip>& strips,
                                                                                                    std::optional<int64_t> inducedTurn, std::vector<ScreenedFieldSum>& screened) const {
    if (!_isSetUp) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "MMF_BOUNDARY: get_window_boundary_field_screened called before setup_window_boundary");
    }
    if (_multiWindow) {
        throw NotImplementedException("MMF_BOUNDARY on a multi-window core: foil screening of the wall sheets is not implemented yet");
    }
    if (_axisymmetricWindow) {
        // A round-post window: each plate ring is screened by the strips between it and the point, and the
        // correction's post and outer parts by the strips between the point and that wall, at the point's height.
        double fieldX = 0;
        double fieldY = 0;
        for (const auto& part : _axisymmetricWindow->wall_field_parts(_axisymmetricWallSources, pointX, pointY)) {
            auto crossed = strips_between(strips, part.sourceX, part.sourceY, pointX, pointY, std::nullopt, inducedTurn);
            if (crossed.empty()) {
                fieldX += part.fieldX;
                fieldY += part.fieldY;
            }
            else {
                add_screened(screened, 0, std::move(crossed), part.fieldX, part.fieldY);
            }
        }
        return {fieldX, fieldY};
    }
    // Every sheet whole and unscreened first (the fast path); a sheet with strips in the way is then taken out
    // whole and put back piece by piece.
    auto [fieldX, fieldY] = get_window_boundary_field(pointX, pointY, 1.0);
    for (const auto& sheet : _sheets) {
        screen_sheet(sheet, pointX, pointY, strips, inducedTurn, 0, fieldX, fieldY, screened);
    }
    return {fieldX, fieldY};
}

namespace {
// ABT #2384: the gap slots' reply to the conductors beside their mouths (CoilMesher::SlotMouth). The lattice images a
// conductor in the column face as if it were ferrite across a gap's mouth; the slot's own map gives the exact reply, which
// is the lattice's plus sheets on the mouth whose currents follow the conductor's (slot_correction_currents). Per piece
// of every mouth, its sheets of unit current imaged in the lattice; per conductor, the pieces' currents per ampere of it.
// Linear in the conductors' currents, so it is added wherever their images are: the turn sums, the width cells' field
// and the parallel split's potentials. Single rectangular windows of the neutral (MMF_BOUNDARY) frame only.
struct SlotCorrection {
    std::vector<CoilMesher::SlotMouth> mouths;
    std::vector<std::vector<WindowWallSheet>> imagedSheetsPerPiece;

    static std::optional<SlotCorrection> of(Magnetic magnetic) {
        auto core = magnetic.get_core();
        if (!core.get_processed_description() || core.get_processed_description()->get_winding_windows().size() != 1 ||
            core.get_shape_family() == CoreShapeFamily::T || AxisymmetricWindow::applies(core, magnetic.get_coil())) {
            return std::nullopt;
        }
        SlotCorrection correction;
        correction.mouths = CoilMesher::slot_mouths(magnetic);
        if (correction.mouths.empty()) {
            return std::nullopt;
        }
        for (const auto& mouth : correction.mouths) {
            const auto pieces = CoilMesher::slot_correction_pieces(mouth);
            const size_t firstPiece = correction.imagedSheetsPerPiece.size();
            for (const auto& piece : pieces) {
                correction.imagedSheetsPerPiece.push_back(CoilMesher::image_window_wall_sheets({piece}, core));
            }
            // The mouth seen from afar (ABT #2384, cost): about its centre each piece is a uniform sheet over [a, b] along
            // y, so the mouth's pieces carrying c_k are, about an image centre, the moments
            // M_n = (sigma j)^n mu_n, mu_n = sum_k c_k <y^n>_k, <y^n>_k = (b^(n+1) - a^(n+1)) / ((n + 1) (b - a)),
            // sigma = -1 where the image mirrors y. Far images then cost 13 terms whatever the number of pieces.
            MouthMultipole multipole;
            multipole.firstPiece = firstPiece;
            multipole.numberPieces = pieces.size();
            double low = std::numeric_limits<double>::max();
            double high = std::numeric_limits<double>::lowest();
            for (const auto& piece : pieces) {
                low = std::min({low, piece.start[1], piece.end[1]});
                high = std::max({high, piece.start[1], piece.end[1]});
            }
            const double centreY = 0.5 * (low + high);
            multipole.farDistanceSquared = 4 * (high - low) * (high - low);
            for (const auto& piece : pieces) {
                const double a = std::min(piece.start[1], piece.end[1]) - centreY;
                const double b = std::max(piece.start[1], piece.end[1]) - centreY;
                std::array<double, MouthMultipole::terms> moments{};
                double powerA = a;
                double powerB = b;
                for (size_t n = 0; n < MouthMultipole::terms; ++n) {
                    moments[n] = (powerB - powerA) / (static_cast<double>(n + 1) * (b - a));
                    powerA *= a;
                    powerB *= b;
                }
                multipole.pieceMoments.push_back(moments);
            }
            const auto& firstImages = correction.imagedSheetsPerPiece[firstPiece];
            for (size_t image = 0; image < firstImages.size(); ++image) {
                double imageLow = std::numeric_limits<double>::max();
                double imageHigh = std::numeric_limits<double>::lowest();
                for (size_t piece = 0; piece < pieces.size(); ++piece) {
                    const auto& sheet = correction.imagedSheetsPerPiece[firstPiece + piece][image];
                    imageLow = std::min({imageLow, sheet.start[1], sheet.end[1]});
                    imageHigh = std::max({imageHigh, sheet.start[1], sheet.end[1]});
                }
                const double imageCentreY = 0.5 * (imageLow + imageHigh);
                const auto& firstSheet = firstImages[image];
                const double firstOffset = 0.5 * (firstSheet.start[1] + firstSheet.end[1]) - imageCentreY;
                const double originalOffset = 0.5 * (pieces[0].start[1] + pieces[0].end[1]) - centreY;
                multipole.imageCentres.emplace_back(firstSheet.start[0], imageCentreY);
                multipole.imageFactors.push_back(firstSheet.current);
                multipole.imageMirrored.push_back((firstOffset > 0) != (originalOffset > 0));
            }
            correction.multipoles.push_back(std::move(multipole));
        }
        return correction;
    }
    size_t number_pieces() const {
        return imagedSheetsPerPiece.size();
    }

    struct MouthMultipole {
        static constexpr size_t terms = 13;
        size_t firstPiece = 0;
        size_t numberPieces = 0;
        double farDistanceSquared = 0;
        std::vector<std::array<double, terms>> pieceMoments;
        std::vector<std::complex<double>> imageCentres;
        std::vector<double> imageFactors;
        std::vector<bool> imageMirrored;
    };
    std::vector<MouthMultipole> multipoles;

    // Everything of the pieces' field at one point that does not depend on their currents: per piece its exact field from
    // the images near the point, per mouth the far images' sums f / D^(n+1) (D = image centre - point), split by mirroring.
    struct PointBasis {
        std::vector<std::pair<double, double>> near;
        std::vector<std::array<std::complex<double>, MouthMultipole::terms>> farDirect;
        std::vector<std::array<std::complex<double>, MouthMultipole::terms>> farMirrored;
    };
    PointBasis point_basis(double pointX, double pointY) const {
        PointBasis basis;
        basis.near.assign(number_pieces(), {0.0, 0.0});
        basis.farDirect.assign(multipoles.size(), {});
        basis.farMirrored.assign(multipoles.size(), {});
        const std::complex<double> point(pointX, pointY);
        for (size_t mouth = 0; mouth < multipoles.size(); ++mouth) {
            const auto& multipole = multipoles[mouth];
            for (size_t image = 0; image < multipole.imageCentres.size(); ++image) {
                const std::complex<double> distance = multipole.imageCentres[image] - point;
                if (std::norm(distance) >= multipole.farDistanceSquared) {
                    auto& sums = multipole.imageMirrored[image] ? basis.farMirrored[mouth] : basis.farDirect[mouth];
                    const std::complex<double> inverse = 1.0 / distance;
                    std::complex<double> power = multipole.imageFactors[image] * inverse;
                    for (size_t n = 0; n < MouthMultipole::terms; ++n) {
                        sums[n] += power;
                        power *= inverse;
                    }
                    continue;
                }
                for (size_t piece = 0; piece < multipole.numberPieces; ++piece) {
                    const auto& sheet = imagedSheetsPerPiece[multipole.firstPiece + piece][image];
                    auto [x, y] = MagneticFieldStrengthMmfBoundaryModel::calculate_sheet_field(sheet, sheet.current, pointX, pointY);
                    basis.near[multipole.firstPiece + piece].first += x;
                    basis.near[multipole.firstPiece + piece].second += y;
                }
            }
        }
        return basis;
    }
    // Each piece's own field (unit current) at the point of `basis`.
    std::vector<std::pair<double, double>> piece_fields(const PointBasis& basis) const {
        auto fields = basis.near;
        for (size_t mouth = 0; mouth < multipoles.size(); ++mouth) {
            const auto& multipole = multipoles[mouth];
            std::array<std::complex<double>, MouthMultipole::terms> perMoment;
            std::complex<double> minusJPower = 1;
            std::complex<double> jPower = 1;
            for (size_t n = 0; n < MouthMultipole::terms; ++n) {
                perMoment[n] = (minusJPower * basis.farDirect[mouth][n] + jPower * basis.farMirrored[mouth][n]) / (2 * std::numbers::pi);
                minusJPower *= std::complex<double>(0, -1);
                jPower *= std::complex<double>(0, 1);
            }
            for (size_t piece = 0; piece < multipole.numberPieces; ++piece) {
                std::complex<double> sum = 0;
                for (size_t n = 0; n < MouthMultipole::terms; ++n) {
                    sum += multipole.pieceMoments[piece][n] * perMoment[n];
                }
                fields[multipole.firstPiece + piece].first += sum.imag();
                fields[multipole.firstPiece + piece].second += sum.real();
            }
        }
        return fields;
    }
    // The field at the point of `basis` of the pieces carrying the real `currents`.
    std::pair<double, double> combine(const PointBasis& basis, const std::vector<double>& currents) const {
        double fieldX = 0;
        double fieldY = 0;
        for (size_t piece = 0; piece < currents.size(); ++piece) {
            fieldX += currents[piece] * basis.near[piece].first;
            fieldY += currents[piece] * basis.near[piece].second;
        }
        // Hy + j Hx = 1 / (2 pi) sum_n (-1)^n M_n / D^(n+1), M_n = (sigma j)^n mu_n: per n, (-j)^n on direct images and
        // j^n on mirrored ones.
        std::complex<double> sum = 0;
        for (size_t mouth = 0; mouth < multipoles.size(); ++mouth) {
            const auto& multipole = multipoles[mouth];
            std::complex<double> minusJPower = 1;
            std::complex<double> jPower = 1;
            for (size_t n = 0; n < MouthMultipole::terms; ++n) {
                double moment = 0;
                for (size_t piece = 0; piece < multipole.numberPieces; ++piece) {
                    moment += currents[multipole.firstPiece + piece] * multipole.pieceMoments[piece][n];
                }
                sum += moment * (minusJPower * basis.farDirect[mouth][n] + jPower * basis.farMirrored[mouth][n]);
                minusJPower *= std::complex<double>(0, -1);
                jPower *= std::complex<double>(0, 1);
            }
        }
        sum /= 2 * std::numbers::pi;
        return {fieldX + sum.imag(), fieldY + sum.real()};
    }
    // Per piece (every mouth's, in order), its current per ampere of a line current at (x, y).
    // `preimages` (per mouth, in/out): a nearby point's slot preimages to start the inverse maps from.
    std::vector<double> currents_per_ampere(double x, double y, std::vector<std::optional<std::complex<double>>>& preimages) const {
        std::vector<double> currents;
        currents.reserve(number_pieces());
        for (size_t mouthIndex = 0; mouthIndex < mouths.size(); ++mouthIndex) {
            const auto perMouth = CoilMesher::slot_correction_currents(mouths[mouthIndex], x, y, &preimages[mouthIndex]);
            currents.insert(currents.end(), perMouth.begin(), perMouth.end());
        }
        return currents;
    }
    // The same for a conductor's uniform section, as the average over it: the reply is a smooth function of the source
    // point, but beside a mouth corner it varies on the scale of a cell (4 x 4 Gauss-Legendre points over a rectangle turned
    // by `angle`, 3 radii x 8 angles over a disc).
    std::vector<double> currents_over_section(double x, double y, double halfWidth, double halfHeight, double angle, bool round, double radius) const {
        static constexpr double nodes[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
        static constexpr double weights[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
        std::vector<double> currents(number_pieces(), 0.0);
        // The section's points are close together: each inverse map starts from the previous point's preimage.
        std::vector<std::optional<std::complex<double>>> preimages(mouths.size());
        auto add = [&](double px, double py, double weight) {
            const auto atPoint = currents_per_ampere(px, py, preimages);
            for (size_t piece = 0; piece < currents.size(); ++piece) {
                currents[piece] += weight * atPoint[piece];
            }
        };
        // Cost (ABT #2384): the reply is smooth on the scale of the section once the section is a few of its sizes from
        // every mouth, so there the average takes fewer points (at 2 section radii and more) or the centre alone (at 8).
        const double sectionRadius = round ? radius : std::hypot(halfWidth, halfHeight);
        double mouthDistance = std::numeric_limits<double>::max();
        for (const auto& mouth : mouths) {
            const double low = std::min(mouth.cornerY, mouth.cornerY + mouth.alongSlot * mouth.width);
            const double high = std::max(mouth.cornerY, mouth.cornerY + mouth.alongSlot * mouth.width);
            const double alongY = y < low ? low - y : (y > high ? y - high : 0.0);
            mouthDistance = std::min(mouthDistance, std::hypot(x - mouth.wallX, alongY));
        }
        if (mouthDistance >= 8 * sectionRadius) {
            add(x, y, 1.0);
            return currents;
        }
        if (round && mouthDistance >= 2 * sectionRadius) {
            // A ring at r^2 = R^2 / 2 (the mean of r^2), 4 angles: exact for a reply quadratic over the disc.
            const double r = radius / std::sqrt(2.0);
            for (size_t k = 0; k < 4; ++k) {
                const double phi = 2 * std::numbers::pi * (static_cast<double>(k) + 0.5) / 4;
                add(x + r * std::cos(phi), y + r * std::sin(phi), 0.25);
            }
            return currents;
        }
        if (round) {
            // r^2 uniform on [0, R^2]: Gauss-Legendre in r^2 (3 points), 8 equal angles.
            static constexpr double radialNodes[3] = {-0.7745966692414834, 0.0, 0.7745966692414834};
            static constexpr double radialWeights[3] = {5.0 / 9, 8.0 / 9, 5.0 / 9};
            for (size_t i = 0; i < 3; ++i) {
                const double r = radius * std::sqrt(0.5 * (1 + radialNodes[i]));
                for (size_t k = 0; k < 8; ++k) {
                    const double phi = 2 * std::numbers::pi * (static_cast<double>(k) + 0.5) / 8;
                    add(x + r * std::cos(phi), y + r * std::sin(phi), radialWeights[i] / 2 / 8);
                }
            }
            return currents;
        }
        const double cosine = std::cos(angle);
        const double sine = std::sin(angle);
        if (mouthDistance >= 2 * sectionRadius) {
            static constexpr double node2 = 0.5773502691896258;
            for (double u : {-node2, node2}) {
                for (double v : {-node2, node2}) {
                    add(x + u * halfWidth * cosine - v * halfHeight * sine, y + u * halfWidth * sine + v * halfHeight * cosine, 0.25);
                }
            }
            return currents;
        }
        for (size_t i = 0; i < 4; ++i) {
            for (size_t k = 0; k < 4; ++k) {
                const double u = nodes[i] * halfWidth;
                const double v = nodes[k] * halfHeight;
                add(x + u * cosine - v * sine, y + u * sine + v * cosine, weights[i] * weights[k] / 4);
            }
        }
        return currents;
    }
    // The field at (x, y) of one piece of unit current with its images, the parts behind foil strips put in `screened`
    // (ABT #1645) under index 0, the rest returned.
    std::pair<double, double> field_screened_piece(size_t piece, double pointX, double pointY, const std::vector<ScreeningStrip>& strips,
                                                   std::optional<int64_t> inducedTurn, std::vector<ScreenedFieldSum>& screened) const {
        double fieldX = 0;
        double fieldY = 0;
        for (const auto& sheet : imagedSheetsPerPiece[piece]) {
            auto [x, y] = MagneticFieldStrengthMmfBoundaryModel::calculate_sheet_field(sheet, sheet.current, pointX, pointY);
            fieldX += x;
            fieldY += y;
            MagneticFieldStrengthMmfBoundaryModel::screen_sheet(sheet, pointX, pointY, strips, inducedTurn, 0, fieldX, fieldY, screened);
        }
        return {fieldX, fieldY};
    }
};

// The same reply in a round-post window (ABT #3603), where the post face and the outer wall answer through AxisymmetricWindow
// instead of the lattice: each mouth piece is a band of the cylinder it lies on, met by the window's correction field.
// It answers the turns' currents and, differentiated by their position, the round turns' induced dipoles.
struct RingSlotCorrection {
    std::vector<CoilMesher::SlotMouth> mouths;
    std::vector<AxisymmetricWindow::WallSources> piecePerUnitCurrent;
    Eigen::MatrixXd coefficients;  // 2 x modes by pieces: each piece's correction (p and q of each mode)

    static std::optional<RingSlotCorrection> of(Magnetic magnetic, const AxisymmetricWindow& window) {
        RingSlotCorrection correction;
        correction.mouths = CoilMesher::slot_mouths(magnetic);
        if (correction.mouths.empty()) {
            return std::nullopt;
        }
        for (const auto& mouth : correction.mouths) {
            for (const auto& piece : CoilMesher::slot_correction_pieces(mouth)) {
                correction.piecePerUnitCurrent.push_back(window.wall_sources({piece}));
            }
        }
        correction.coefficients = Eigen::MatrixXd::Zero(2 * window.modes(), correction.piecePerUnitCurrent.size());
        for (size_t piece = 0; piece < correction.piecePerUnitCurrent.size(); ++piece) {
            const auto& answer = correction.piecePerUnitCurrent[piece].correction;
            for (size_t mode = 1; mode <= answer.modes; ++mode) {
                correction.coefficients(2 * mode - 2, piece) = answer.p[mode];
                correction.coefficients(2 * mode - 1, piece) = answer.q[mode];
            }
        }
        return correction;
    }
    size_t number_pieces() const {
        return piecePerUnitCurrent.size();
    }
    // Per piece, its current per ampere of a ring at (radius, height).
    Eigen::VectorXd currents_per_ampere(double radius, double height) const {
        Eigen::VectorXd currents(number_pieces());
        size_t piece = 0;
        for (const auto& mouth : mouths) {
            for (double current : CoilMesher::slot_correction_currents(mouth, radius, height)) {
                currents[piece++] = current;
            }
        }
        return currents;
    }
    // Per piece, its current per unit radial and per unit axial moment of a round turn's induced dipole there
    // (AxisymmetricWindow::ring_dipole_kernel's moments: I dz = -2 pi mR, I dr = 2 pi mZ).
    Eigen::MatrixX2d currents_per_moment(double radius, double height) const {
        Eigen::MatrixX2d currents(number_pieces(), 2);
        size_t piece = 0;
        for (const auto& mouth : mouths) {
            for (const auto& gradient : CoilMesher::slot_correction_current_gradients(mouth, radius, height)) {
                currents(piece, 0) = -2 * std::numbers::pi * gradient[1];
                currents(piece, 1) = 2 * std::numbers::pi * gradient[0];
                ++piece;
            }
        }
        return currents;
    }
    // {Hr, Hz} at a point of the window, whose basis is given, of each piece with unit current.
    Eigen::Matrix2Xd piece_fields(const AxisymmetricWindow& window, const AxisymmetricWindow::PointBasis& basis, double radius, double height) const {
        Eigen::MatrixXd read(2, 2 * basis.modes);
        for (size_t mode = 1; mode <= basis.modes; ++mode) {
            read(0, 2 * mode - 2) = basis.radialP[mode];
            read(0, 2 * mode - 1) = basis.radialQ[mode];
            read(1, 2 * mode - 2) = basis.axialP[mode];
            read(1, 2 * mode - 1) = basis.axialQ[mode];
        }
        Eigen::Matrix2Xd fields = read * coefficients.topRows(2 * basis.modes);
        for (size_t piece = 0; piece < number_pieces(); ++piece) {
            const auto tail = window.band_tail(piecePerUnitCurrent[piece], radius, height);
            fields(0, piece) += tail.post.first + tail.outer.first;
            fields(1, piece) += piecePerUnitCurrent[piece].correction.uniform + tail.post.second + tail.outer.second;
        }
        return fields;
    }
    // The same of several sets of piece currents (one per column), split by the wall that answers as
    // AxisymmetricWindow::wall_field_parts splits it: a foil between the point and one wall screens that wall's part only.
    std::vector<AxisymmetricWindow::WallParts> fields_by_wall(const AxisymmetricWindow& window, const AxisymmetricWindow::PointBasis& basis, double radius,
                                                              double height, const Eigen::MatrixXd& currentsPerSet) const {
        std::vector<AxisymmetricWindow::WallParts> partsPerSet(currentsPerSet.cols());
        for (size_t piece = 0; piece < number_pieces(); ++piece) {
            const auto parts = AxisymmetricWindow::correction_field_by_wall(piecePerUnitCurrent[piece].correction, basis);
            const auto tail = window.band_tail(piecePerUnitCurrent[piece], radius, height);
            for (size_t set = 0; set < partsPerSet.size(); ++set) {
                const double current = currentsPerSet(piece, set);
                partsPerSet[set].post.first += current * (parts.post.first + tail.post.first);
                partsPerSet[set].post.second += current * (parts.post.second + tail.post.second);
                partsPerSet[set].outer.first += current * (parts.outer.first + tail.outer.first);
                partsPerSet[set].outer.second += current * (parts.outer.second + tail.outer.second);
            }
        }
        return partsPerSet;
    }
};
}  // namespace

namespace {
// Long-lived threads for the independent jobs of a banded solve: the bands of a parallel current split and the passes of a
// banded field (ABT #2897). A thread that ends leaves what it freed in its allocator's caches, where no other thread reuses
// it: hundreds of MB per band of a split (the near-field preconditioner's LU fill), piling up over a run. A thread that
// waits for its next job reuses that memory. Every job still gets a thread of its own at once (an idle one, or a new one
// when none is idle), so as many jobs run at a time as on one new thread per job.
class BandThreads {
  public:
    struct Job {
        std::function<void()> run;  // must not throw
        bool done = false;          // under the threads' mutex
    };
    // Never destroyed: its idle threads wait until the process ends.
    static BandThreads& instance() {
        static BandThreads* threads = new BandThreads();
        return *threads;
    }
    // Hands `job` to an idle thread, or to a new one. Starting a new thread may throw (std::system_error); `job` has then
    // not started.
    void start(Job& job) {
        std::lock_guard<std::mutex> lock(_mutex);
        if (_idle.empty()) {
            auto worker = std::make_unique<Worker>();
            worker->job = &job;
            Worker* started = worker.get();
            worker->thread = std::thread([this, started]() { work(*started); });
            _workers.push_back(std::move(worker));
            return;
        }
        Worker* worker = _idle.back();
        _idle.pop_back();
        worker->job = &job;
        worker->wake.notify_one();
    }
    // Returns when `job` has run.
    void wait(Job& job) {
        std::unique_lock<std::mutex> lock(_mutex);
        _finished.wait(lock, [&job]() { return job.done; });
    }

  private:
    struct Worker {
        std::thread thread;
        std::condition_variable wake;
        Job* job = nullptr;  // under the threads' mutex
    };
    void work(Worker& worker) {
        std::unique_lock<std::mutex> lock(_mutex);
        while (true) {
            worker.wake.wait(lock, [&worker]() { return worker.job != nullptr; });
            Job* job = worker.job;
            lock.unlock();
            job->run();
            lock.lock();
            worker.job = nullptr;
            job->done = true;
            _idle.push_back(&worker);
            _finished.notify_all();
        }
    }
    std::mutex _mutex;
    std::condition_variable _finished;
    std::vector<std::unique_ptr<Worker>> _workers;
    std::vector<Worker*> _idle;
};
} // namespace

WindingWindowMagneticStrengthFieldPhasorOutput MagneticField::calculate_magnetic_field_strength_field(OperatingPoint operatingPoint, Magnetic magnetic, const std::optional<Field>& externalInducedField, const std::optional<std::vector<int8_t>>& customCurrentDirectionPerWinding, std::optional<CoilMesherModels> coilMesherModel, std::optional<ParallelCurrentSplit> parallelCurrentSplit) {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    auto includeFringing = settings.get_magnetic_field_include_fringing();

    // ABT #1314: the parallels of a winding share its current as their impedances dictate, not equally. Solved before any
    // settings guard below (the split always uses the neutral image lattice), at the conditions' temperature unless the
    // caller (WindingLosses) hands in the split it charges the conductors with.
    if (!parallelCurrentSplit) {
        parallelCurrentSplit = calculate_parallel_current_split(magnetic, operatingPoint, operatingPoint.get_conditions().get_ambient_temperature(),
                                                                customCurrentDirectionPerWinding);
    }
    // ABT #2594: a split whose flat turns are cut per band of harmonics is evaluated cut by cut: each pass evaluates the
    // harmonics solved on one cut, with that cut's cells and samples, and the passes' fields are joined in band order.
    if (parallelCurrentSplit && parallelCurrentSplit->flatTurnsPerGeometry.size() > 1) {
        if (_bandedSplit) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR, "Magnetic field: a pass over one cut of the flat turns was handed a split of several cuts");
        }
        if (externalInducedField) {
            const auto index = parallelCurrentSplit->find_frequency_index(externalInducedField->get_frequency());
            parallelCurrentSplit = parallelCurrentSplit->restricted_to_geometry(index ? parallelCurrentSplit->geometryPerFrequency[index.value()] : 0);
        }
        else {
            const ParallelCurrentSplit whole = std::move(parallelCurrentSplit.value());
            struct BandedPass {
                MagneticField& field;
                BandedPass(MagneticField& owner, const ParallelCurrentSplit* split, size_t geometry) : field(owner) {
                    field._bandedSplit = split;
                    field._bandedGeometry = geometry;
                }
                ~BandedPass() { field._bandedSplit = nullptr; }
            };
            // The passes are independent: the first runs here (it also loads whatever the field reads on first use), the
            // others each on a thread of its own when the Settings allow more than one, every thread with its own field
            // object (fresh models, this one's flags), this one's Settings and interpolation samples. They are then joined
            // in cut order, as one after the other: a pass that threw throws where it would have.
            const size_t passes = whole.flatTurnsPerGeometry.size();
            std::vector<WindingWindowMagneticStrengthFieldPhasorOutput> passPerGeometry(passes);
            std::vector<std::exception_ptr> thrownPerGeometry(passes);
            auto run_pass = [&](MagneticField& field, size_t geometry) {
                try {
                    BandedPass guard(field, &whole, geometry);
                    passPerGeometry[geometry] = field.calculate_magnetic_field_strength_field(operatingPoint, magnetic, std::nullopt, customCurrentDirectionPerWinding,
                                                                                             coilMesherModel, whole.restricted_to_geometry(geometry));
                }
                catch (...) {
                    thrownPerGeometry[geometry] = std::current_exception();
                }
            };
            run_pass(*this, 0);
            if (!thrownPerGeometry[0] && passes > 1) {
                if (SharedBuildTasks::available_threads() > 1) {
                    const Settings settings = Settings::GetInstance();
                    const size_t interpolationSamples = FlatTurnCells::frequencyInterpolationSamples;
                    auto fresh_field = [this]() {
                        MagneticField field(_magneticFieldStrengthModel, _magneticFieldStrengthFringingEffectModel);
                        field._includeRoundTurnEddyReaction = _includeRoundTurnEddyReaction;
                        field._includeFoilEddyReaction = _includeFoilEddyReaction;
                        field._returnNetMmfOnWindowWalls = _returnNetMmfOnWindowWalls;
                        field._windowWallFieldCache = _windowWallFieldCache;
                        return field;
                    };
                    std::vector<BandThreads::Job> passJobs(passes);
                    size_t startedPasses = 2;
                    auto wait_all = [&]() {
                        for (size_t geometry = 2; geometry < startedPasses; ++geometry) {
                            BandThreads::instance().wait(passJobs[geometry]);
                        }
                    };
                    try {
                        for (size_t geometry = 2; geometry < passes; ++geometry) {
                            passJobs[geometry].run = [&, geometry]() {
                                Settings::GetInstance() = settings;
                                FlatTurnCells::frequencyInterpolationSamples = interpolationSamples;
                                MagneticField field = fresh_field();
                                run_pass(field, geometry);
                            };
                            BandThreads::instance().start(passJobs[geometry]);
                            startedPasses = geometry + 1;
                        }
                    }
                    catch (...) {
                        wait_all();  // the passes started so far, before the exception leaves
                        throw;
                    }
                    MagneticField field = fresh_field();
                    run_pass(field, 1);
                    wait_all();
                }
                else {
                    for (size_t geometry = 1; geometry < passes && !thrownPerGeometry[geometry - 1]; ++geometry) {
                        run_pass(*this, geometry);
                    }
                }
            }
            WindingWindowMagneticStrengthFieldPhasorOutput joined;
            for (size_t geometry = 0; geometry < passes; ++geometry) {
                if (thrownPerGeometry[geometry]) {
                    std::rethrow_exception(thrownPerGeometry[geometry]);
                }
                WindingWindowMagneticStrengthFieldPhasorOutput pass = std::move(passPerGeometry[geometry]);
                if (geometry == 0) {
                    joined = std::move(pass);
                    continue;
                }
                if (pass.get_quadrature_field_per_frequency().size() != pass.get_field_per_frequency().size()) {
                    throw CalculationException(ErrorCode::CALCULATION_ERROR, "Magnetic field: a pass gave " + std::to_string(pass.get_field_per_frequency().size()) +
                                               " in-phase and " + std::to_string(pass.get_quadrature_field_per_frequency().size()) + " quadrature fields");
                }
                auto& fields = joined.get_mutable_field_per_frequency();
                fields.insert(fields.end(), pass.get_field_per_frequency().begin(), pass.get_field_per_frequency().end());
                auto& quadratureFields = joined.get_mutable_quadrature_field_per_frequency();
                quadratureFields.insert(quadratureFields.end(), pass.get_quadrature_field_per_frequency().begin(), pass.get_quadrature_field_per_frequency().end());
            }
            return joined;
        }
    }
    // In a pass over one cut: whether a harmonic is evaluated in it (solved on its cut; one the split did not solve, in the
    // first pass, as without bands).
    auto in_banded_pass = [this](double frequency) {
        const auto index = _bandedSplit->find_frequency_index(frequency);
        return index ? _bandedSplit->geometryPerFrequency.at(index.value()) == _bandedGeometry : _bandedGeometry == 0;
    };

    // ABT #835: DOWELL is a 1-D MMF STAIRCASE, not a 2-D kernel. Its step contribution
    // (fieldStep = I / windingBreadth, applied whole/half/not-at-all by comparing the
    // inducing and induced x) carries NO distance dependence at all — so every filament it
    // is handed counts as a whole extra conductor in the staircase, wherever it sits.
    //
    // The inducing mesh, however, expands each turn into a (2M+1)x(2N+1) lattice of
    // method-of-images filaments, because the 2-D kernels (Lammeraner, Binns-Lawrenson,
    // Albach) NEED those images to satisfy the high-permeability wall boundary condition.
    // Feeding them to Dowell is doubly wrong: the axial images sit at the SAME x as their
    // parent and simply triple every real step, while the inner radial images sit to the
    // left of every real turn and each add a full step — a constant pedestal that dominated
    // the result. On the 12-turn P 3.3/2.6 fixture that read H ~16x high at the first layer
    // and proximity loss 2.27 W against ALBACH/LAMMERANER/BINNS's 0.038 W (~60x, since loss
    // goes as H^2).
    //
    // Dowell's 1-D formulation already embodies the wall boundary condition, so it must see
    // the REAL conductors only. Suppressing mirroring for this model alone brings it to
    // 0.0362 W — within 6% of the 2-D models — while leaving them their images (they drop to
    // 0.0297 W without them, so this cannot be a global change).
    std::optional<SettingsGuard<int>> dowellMirroringGuard;
    if (_magneticFieldStrengthModel == MagneticFieldStrengthModels::DOWELL) {
        dowellMirroringGuard.emplace(settings, &Settings::get_magnetic_field_mirroring_dimension,
                                     &Settings::set_magnetic_field_mirroring_dimension, 0);
    }

    CoilMesher coilMesher; 
    // The inducing mesh: its points once (the same at every harmonic) and, per harmonic, its frequency and the value
    // of every point (see InducingCoilMesh).
    std::vector<FieldPoint> inducingPoints;
    std::vector<double> inducingFrequencies;
    std::vector<std::vector<double>> inducingValues;
    auto core = magnetic.get_core();

    // A core supplied as functionalDescription-only (e.g. a MAS file saved
    // without processedDescription) has no columns/winding-window geometry yet.
    // The field calculation (and the CoilMesher it invokes via `magnetic`) needs
    // that geometry, so process it here and write it back into `magnetic` —
    // otherwise get_columns() below, and the mesher, would throw
    // CoreNotProcessedException. `magnetic` is taken by value, so this is local.
    if (!core.get_processed_description()) {
        core.process_data();
    }
    if (!core.is_gap_processed()) {
        core.process_gap_or_throw();
    }
    magnetic.set_core(core);
    auto gapping = core.get_functional_description().get_gapping();
    double coreColumnWidth = core.get_columns()[0].get_width();
    auto processedDescription = core.get_processed_description().value();
    double coreWidth = processedDescription.get_width();
    auto coreShapeFamily = core.get_shape_family();

    // A rod's end-face charges (rod_end_field_per_charge): its geometry, and its inductance for the flux per ampere-turn.
    std::optional<RodGeometry> rodGeometry;
    double rodFluxPerAmpereTurnOverTurns = 0;
    if (coreShapeFamily == CoreShapeFamily::ROD) {
        if (_magneticFieldStrengthModel == MagneticFieldStrengthModels::ALBACH ||
            _magneticFieldStrengthModel == MagneticFieldStrengthModels::IMAGED_MMF_SHEETS) {
            throw NotImplementedException("Magnetic field on a rod core: the rod's end-face flux is added in the per-point field of the image "
                                          "lattice models, not in " + std::string(magic_enum::enum_name(_magneticFieldStrengthModel)));
        }
        auto rodDimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
        if (!rodDimensions.count("A") || !(rodDimensions.at("A") > 0) || !rodDimensions.count("B") || !(rodDimensions.at("B") > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Magnetic field on a rod core: the rod needs its diameter A and length B");
        }
        const double bore = rodDimensions.count("H") ? rodDimensions.at("H") : 0.0;
        rodGeometry = RodGeometry{rodDimensions.at("A") / 2, bore / 2, rodDimensions.at("B") / 2};
        const double numberTurns = static_cast<double>(magnetic.get_coil().get_functional_description()[0].get_number_turns());
        MagnetizingInductance magnetizingInductanceModel;
        const double inductance = resolve_dimensional_values(
            magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), magnetic.get_coil()).get_magnetizing_inductance());
        if (!(inductance > 0) || !(numberTurns > 0)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Magnetic field on a rod core: non-positive inductance or turns");
        }
        // Phi = L / N0^2 x (net ampere-turns, in winding 0's turns).
        rodFluxPerAmpereTurnOverTurns = inductance / (numberTurns * numberTurns);
    }

    // ALBACH model uses axisymmetric Biot-Savart (circular current loops), which produces
    // radially symmetric fields. This is incorrect for toroidal cores where turns are placed
    // at specific angular positions -- the field should be localized near the wire, not uniform
    // around the toroid. Fall back to BINNS_LAWRENSON which works in 2D Cartesian and
    // naturally handles the actual (x,y) positions of wire segments.
    if (coreShapeFamily == CoreShapeFamily::T && _magneticFieldStrengthModel == MagneticFieldStrengthModels::ALBACH) {
        _magneticFieldStrengthModel = MagneticFieldStrengthModels::BINNS_LAWRENSON;
        _model = factory(_magneticFieldStrengthModel);
    }

    // Multi-column winding: ALBACH folds r = |x|, modelling every turn as a circular
    // loop around the MAIN column — the wrong topology for turns wound on another
    // column (a lateral leg is not a solid of revolution about the central axis).
    // Fall back to BINNS_LAWRENSON, whose 2D Cartesian filaments plus the per-window
    // mirror images handle any placement.
    bool multiWindowCore = coreShapeFamily != CoreShapeFamily::T && core.get_winding_windows().size() > 1;
    std::vector<WindowRegion> windowRegions;
    if (multiWindowCore) {
        windowRegions = CoilMesher::window_regions(core);
    }
    auto window_of_point = [&](double pointX, double pointY) -> std::optional<size_t> {
        for (size_t regionIndex = 0; regionIndex < windowRegions.size(); ++regionIndex) {
            if (windowRegions[regionIndex].contains(pointX, pointY)) {
                return regionIndex;
            }
        }
        return std::nullopt;
    };
    if (multiWindowCore && _magneticFieldStrengthModel == MagneticFieldStrengthModels::ALBACH) {
        _magneticFieldStrengthModel = MagneticFieldStrengthModels::BINNS_LAWRENSON;
        _model = factory(_magneticFieldStrengthModel);
    }

    // ABT #1304: a window-boundary fringing model (MMF_BOUNDARY) is only consistent with a conductor field built the
    // same way, so it is refused -- not silently replaced -- wherever that field cannot be built.
    const bool windowBoundaryModel = _fringingEffectModel->is_window_boundary_model();
    if (windowBoundaryModel) {
        const std::string name = "Fringing effect model " + std::string(magic_enum::enum_name(_magneticFieldStrengthFringingEffectModel));
        if (coreShapeFamily == CoreShapeFamily::T) {
            throw ModelNotAvailableException(name + " is not available for toroids: they have no rectangular window boundary");
        }
        // Field models whose images are pure 2-D. The mu -> inf image lattice is a 2-D construct, so the images must not
        // fade with distance while their wall-sheet partners do not: LAMMERANER keeps its finite-turn-length factor on the
        // conductor itself and gives its images the 2-D field (it scaled them too, and the far cells stopped being
        // neutral: 11.7 % at M = 1, 19 % at M = 2 on a 40-turn E 42 inductor, against 0.02 % with BINNS_LAWRENSON).
        if (_magneticFieldStrengthModel != MagneticFieldStrengthModels::BINNS_LAWRENSON &&
            _magneticFieldStrengthModel != MagneticFieldStrengthModels::LAMMERANER) {
            throw ModelNotAvailableException(name + " needs a field model with pure 2-D images (BINNS_LAWRENSON or LAMMERANER), not " +
                                             std::string(magic_enum::enum_name(_magneticFieldStrengthModel)));
        }
        if (!settings.get_magnetic_field_include_fringing()) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, name + " IS the core's field (gaps and ferrite): it cannot be used with fringing disabled");
        }
    }
    // ABT #2758: the window's net ampere-turns returned on its walls (see _returnNetMmfOnWindowWalls). A window-boundary
    // model already returns them; otherwise the wall sources are imaged in the conductors' own lattice, which only the
    // CENTER mesher's complete cells provide, and only a four-walled single rectangular window has those walls.
    const bool netMmfOnWalls = _returnNetMmfOnWindowWalls && !windowBoundaryModel;
    if (netMmfOnWalls) {
        if (coreShapeFamily == CoreShapeFamily::T || coreShapeFamily == CoreShapeFamily::DRUM || multiWindowCore) {
            throw ModelNotAvailableException("Net MMF on the window walls needs a single rectangular window with four ferrite walls, not a " +
                                             std::string(magic_enum::enum_name(coreShapeFamily)) + (multiWindowCore ? " with several windows" : ""));
        }
        if (_magneticFieldStrengthModel != MagneticFieldStrengthModels::BINNS_LAWRENSON &&
            _magneticFieldStrengthModel != MagneticFieldStrengthModels::LAMMERANER) {
            throw ModelNotAvailableException("Net MMF on the window walls needs a field model with pure 2-D images (BINNS_LAWRENSON or LAMMERANER), not " +
                                             std::string(magic_enum::enum_name(_magneticFieldStrengthModel)));
        }
        if (!coilMesherModel || coilMesherModel.value() != CoilMesherModels::CENTER || !settings.get_magnetic_field_mirroring_complete_cells() ||
            settings.get_magnetic_field_mirroring_neutral_cells()) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Net MMF on the window walls needs the conductors imaged by the CENTER mesher in complete cells, "
                                        "the lattice the wall sources are imaged in");
        }
    }
    // One point per turn with its complete-cell lattice: a flat conductor is ONE exact rectangle in the Binns-Lawrenson
    // kernel. The Wang mesher's two full-current points were only correct for the retired Wang field model, whose own
    // formulas halved them; every field model counts the turn's current twice from them.
    std::optional<CoilMesherModels> mesherToUse = coilMesherModel;
    // A toroid's crossings are seen per region of the ring, with the core's replies (CENTER mesher), whatever the wire.
    if (coreShapeFamily == CoreShapeFamily::T && !mesherToUse) {
        mesherToUse = CoilMesherModels::CENTER;
    }
    std::optional<SettingsGuard<bool>> completeCellsGuard;
    std::optional<SettingsGuard<bool>> neutralCellsGuard;
    if (windowBoundaryModel) {
        mesherToUse = CoilMesherModels::CENTER;
        completeCellsGuard.emplace(settings, &Settings::get_magnetic_field_mirroring_complete_cells,
                                   &Settings::set_magnetic_field_mirroring_complete_cells, true);
        neutralCellsGuard.emplace(settings, &Settings::get_magnetic_field_mirroring_neutral_cells,
                                  &Settings::set_magnetic_field_mirroring_neutral_cells, true);
    }
    // ABT #1304: flat inducing turns are exact Binns-Lawrenson rectangles (one per turn) on the neutral path and whenever
    // the caller asks for the CENTER mesher under BINNS_LAWRENSON. Then the width samples can take the turns' field
    // (the #182 exclusion guards only against filament stand-ins) and they are kept on ungapped cores too.
    const bool exactFlatInducing = windowBoundaryModel ||
        (mesherToUse && mesherToUse.value() == CoilMesherModels::CENTER && _magneticFieldStrengthModel == MagneticFieldStrengthModels::BINNS_LAWRENSON);
    // A round-post window on the neutral path is a solid of revolution (AxisymmetricWindow): rings imaged in the plates,
    // the post face and the outer wall met by the window's correction field. The mesher and the wall sources decide it
    // by the same rule.
    std::optional<AxisymmetricWindow> axisymmetricWindow;
    if (windowBoundaryModel && AxisymmetricWindow::applies(core, magnetic.get_coil())) {
        axisymmetricWindow = AxisymmetricWindow::from_core(core);
    }
    _model->_axisymmetricWindow = axisymmetricWindow;
    // ABT #2384: the gap slots' reply to the conductors beside their mouths (SlotCorrection), in the neutral frame of a
    // single rectangular window (the CENTER lattice). The round-post and multi-window frames image their own way.
    std::optional<SlotCorrection> slotCorrection;
    if (windowBoundaryModel && !axisymmetricWindow && !multiWindowCore && coreShapeFamily != CoreShapeFamily::T && mesherToUse &&
        mesherToUse.value() == CoilMesherModels::CENTER) {
        slotCorrection = SlotCorrection::of(magnetic);
    }
    std::optional<RingSlotCorrection> ringSlotCorrection;
    if (axisymmetricWindow) {
        ringSlotCorrection = RingSlotCorrection::of(magnetic, axisymmetricWindow.value());
    }

    // MAS excitation convention (2026-09-24): direction by isolation side, not by index.
    std::vector<int8_t> currentDirectionPerWinding;
    if (!customCurrentDirectionPerWinding) {
        currentDirectionPerWinding = CoilMesher::calculate_current_direction_per_winding(magnetic, operatingPoint);
    }
    else {
        currentDirectionPerWinding = customCurrentDirectionPerWinding.value();
    }

    // Phase of each winding's current per inducing harmonic, aligned with inducingValues.
    std::vector<std::vector<double>> currentPhasePerHarmonicPerWinding;
    std::vector<std::optional<double>> gaugePhasePerHarmonic;
    std::vector<std::vector<double>> meshAmplitudePerHarmonicPerWinding;
    std::vector<std::vector<double>> currentAmplitudePerHarmonicPerWinding;
    if (externalInducedField){
        auto aux = coilMesher.generate_mesh_inducing_coil_phasors(magnetic, operatingPoint, settings.get_winding_losses_harmonic_tolerance(), currentDirectionPerWinding, mesherToUse,
                                                                       parallelCurrentSplit.has_value());
        // We only process the harmonic that comes from the external field
        inducingPoints = std::move(aux.points);
        for (size_t auxIndex = 0; auxIndex < aux.frequencyPerHarmonic.size(); ++auxIndex) {
            if (aux.frequencyPerHarmonic[auxIndex] == externalInducedField.value().get_frequency()) {
                inducingFrequencies.push_back(aux.frequencyPerHarmonic[auxIndex]);
                inducingValues.push_back(std::move(aux.valuePerHarmonic[auxIndex]));
                currentPhasePerHarmonicPerWinding.push_back(aux.currentPhasePerHarmonicPerWinding[auxIndex]);
                gaugePhasePerHarmonic.push_back(aux.gaugePhasePerHarmonic[auxIndex]);
                meshAmplitudePerHarmonicPerWinding.push_back(aux.amplitudePerHarmonicPerWinding[auxIndex]);
                currentAmplitudePerHarmonicPerWinding.push_back(aux.currentAmplitudePerHarmonicPerWinding[auxIndex]);
                break;
            }
        }
    }
    else {
        auto aux = coilMesher.generate_mesh_inducing_coil_phasors(magnetic, operatingPoint, settings.get_winding_losses_harmonic_tolerance(), currentDirectionPerWinding, mesherToUse,
                                                                       parallelCurrentSplit.has_value());
        // The mesh's points once; per harmonic of this pass, its frequency and the values of the points.
        inducingPoints = std::move(aux.points);
        inducingFrequencies.reserve(aux.frequencyPerHarmonic.size());
        inducingValues.reserve(aux.valuePerHarmonic.size());
        for (size_t auxIndex = 0; auxIndex < aux.frequencyPerHarmonic.size(); ++auxIndex) {
            if (_bandedSplit && !in_banded_pass(aux.frequencyPerHarmonic[auxIndex])) {
                continue;
            }
            inducingFrequencies.push_back(aux.frequencyPerHarmonic[auxIndex]);
            inducingValues.push_back(std::move(aux.valuePerHarmonic[auxIndex]));
            currentPhasePerHarmonicPerWinding.push_back(std::move(aux.currentPhasePerHarmonicPerWinding.at(auxIndex)));
            gaugePhasePerHarmonic.push_back(aux.gaugePhasePerHarmonic.at(auxIndex));
            meshAmplitudePerHarmonicPerWinding.push_back(std::move(aux.amplitudePerHarmonicPerWinding.at(auxIndex)));
            currentAmplitudePerHarmonicPerWinding.push_back(std::move(aux.currentAmplitudePerHarmonicPerWinding.at(auxIndex)));
        }
    }
    if (currentPhasePerHarmonicPerWinding.size() != inducingValues.size() || gaugePhasePerHarmonic.size() != inducingValues.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Magnetic field: " + std::to_string(inducingValues.size()) + " inducing harmonics but " +
                                   std::to_string(currentPhasePerHarmonicPerWinding.size()) + " sets of winding current phases");
    }

    if (!magnetic.get_coil().get_turns_description()) {
        throw CoilNotProcessedException("Missing turns description in coil");
    }
    _wirePerWinding = magnetic.get_mutable_coil().get_wires();
    _model->_wirePerWinding = _wirePerWinding;
    
    // Precompute wire dimensions for performance (avoid repeated calculations)
    _wireMaxOuterWidth.clear();
    _wireMaxOuterHeight.clear();
    _wireMaxOuterWidth.reserve(_wirePerWinding.size());
    _wireMaxOuterHeight.reserve(_wirePerWinding.size());
    for (auto& wire : _wirePerWinding) {
        _wireMaxOuterWidth.push_back(wire.get_maximum_outer_width());
        _wireMaxOuterHeight.push_back(wire.get_maximum_outer_height());
    }
    _model->_wireMaxOuterWidth = _wireMaxOuterWidth;
    _model->_wireMaxOuterHeight = _wireMaxOuterHeight;

    // ABT #376: Dowell needs the winding breadth b — the window dimension the layers run along,
    // which for MKF's concentric windows is the window HEIGHT (layers stack radially, the field
    // runs axially). Supplied to every model; only Dowell reads it.
    {
        auto bobbin = magnetic.get_mutable_coil().resolve_bobbin();
        if (bobbin.get_processed_description()) {
            auto bobbinWindingWindows = bobbin.get_processed_description()->get_winding_windows();
            if (!bobbinWindingWindows.empty() && bobbinWindingWindows[0].get_height()) {
                _model->_windingWindowBreadth = bobbinWindingWindows[0].get_height().value();
            }
        }
    }
    
    auto turns = magnetic.get_coil().get_turns_description().value();
    std::vector<size_t> windingIndexPerTurn(turns.size());
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        windingIndexPerTurn[turnIndex] = magnetic.get_mutable_coil().get_winding_index_by_name(turns[turnIndex].get_winding());
    }
    // ABT #1314: the current groups the turns are summed in: the windings, or with a parallel split every strand.
    std::vector<size_t> groupPerTurn = windingIndexPerTurn;
    size_t numberCurrentGroups = magnetic.get_coil().get_functional_description().size();
    std::vector<double> dcDividerPerTurn;
    if (parallelCurrentSplit) {
        if (parallelCurrentSplit->strandPerTurn.size() != turns.size()) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR, "Parallel current split: split for " + std::to_string(parallelCurrentSplit->strandPerTurn.size()) +
                                       " turns, coil has " + std::to_string(turns.size()));
        }
        groupPerTurn = parallelCurrentSplit->strandPerTurn;
        numberCurrentGroups = parallelCurrentSplit->windingPerStrand.size();
        // The share the CoilMesher put on each turn's inducing points (its DC divider); the split replaces it.
        dcDividerPerTurn = WindingOhmicLosses::calculate_ohmic_losses(magnetic.get_coil(), operatingPoint, defaults.ambientTemperature).get_current_divider_per_turn().value();
    }

    // ABT #1645: every foil turn is a thin strip that screens the field crossing it (see ScreeningStrip). Without
    // foil, or with the foil eddy reaction off (ABT #3563), the list is empty and nothing below changes.
    std::vector<ScreeningStrip> screeningStrips;
    for (size_t turnIndex = 0; _includeFoilEddyReaction && turnIndex < turns.size(); ++turnIndex) {
        size_t windingIndex = windingIndexPerTurn[turnIndex];
        const auto& wire = _wirePerWinding[windingIndex];
        if (wire.get_type() != WireType::FOIL) {
            continue;
        }
        if (parallelCurrentSplit && turnIndex < parallelCurrentSplit->flatTurnPerTurn.size() && parallelCurrentSplit->flatTurnPerTurn[turnIndex]) {
            continue;  // a foil resolved into width cells screens through its own cells and face sheets
        }
        if (!wire.get_conducting_width() || !wire.get_conducting_height()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Foil screening: the foil of turn " + turns[turnIndex].get_name() + " has no conducting width or height");
        }
        const double conductingWidth = resolve_dimensional_values(wire.get_conducting_width().value());
        const double conductingHeight = resolve_dimensional_values(wire.get_conducting_height().value());
        const auto& coordinates = turns[turnIndex].get_coordinates();
        if (coordinates.size() < 2) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Foil screening: turn " + turns[turnIndex].get_name() + " has no 2D coordinates");
        }
        // In the conductor's own frame (the Binns-Lawrenson kernel's) the width runs along x and the height along y;
        // the turn's rotation turns that frame by +rotation.
        const bool heightIsWide = conductingHeight >= conductingWidth;
        const double localTangentX = heightIsWide ? 0.0 : 1.0;
        const double localTangentY = heightIsWide ? 1.0 : 0.0;
        double angle = 0;
        if (turns[turnIndex].get_rotation()) {
            angle = turns[turnIndex].get_rotation().value() / 180 * std::numbers::pi;
        }
        ScreeningStrip strip;
        strip.centreX = coordinates[0];
        strip.centreY = coordinates[1];
        strip.tangentX = localTangentX * cos(angle) - localTangentY * sin(angle);
        strip.tangentY = localTangentX * sin(angle) + localTangentY * cos(angle);
        strip.normalX = -strip.tangentY;
        strip.normalY = strip.tangentX;
        strip.width = std::max(conductingWidth, conductingHeight);
        strip.thickness = std::min(conductingWidth, conductingHeight);
        strip.windingIndex = windingIndex;
        strip.turnIndex = static_cast<int64_t>(turnIndex);
        screeningStrips.push_back(strip);
    }
    // Per harmonic, each strip's T = 1 / (1 + j W t / (pi delta^2)) at that harmonic's skin depth (1 at DC).
    auto strip_transmissions = [&](double frequency) {
        std::vector<std::complex<double>> transmissions(screeningStrips.size(), 1.0);
        if (!(frequency > 0)) {
            return transmissions;
        }
        double temperature = operatingPoint.get_conditions().get_ambient_temperature();
        for (size_t stripIndex = 0; stripIndex < screeningStrips.size(); ++stripIndex) {
            const auto& strip = screeningStrips[stripIndex];
            double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(_wirePerWinding[strip.windingIndex], frequency, temperature);
            double reaction = strip.width * strip.thickness / (std::numbers::pi * skinDepth * skinDepth);
            transmissions[stripIndex] = 1.0 / std::complex<double>(1.0, reaction);
        }
        return transmissions;
    };

    // Set up IMAGED_MMF_SHEETS: turn rectangles/filaments and gap sheets in the image lattice.
    if (_magneticFieldStrengthModel == MagneticFieldStrengthModels::IMAGED_MMF_SHEETS) {
        auto imagedModel = std::dynamic_pointer_cast<MagneticFieldStrengthImagedMmfSheetsModel>(_model);
        if (!imagedModel) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR, "IMAGED_MMF_SHEETS selected but the model instance is of another type");
        }
        auto ohmicLosses = WindingOhmicLosses::calculate_ohmic_losses(magnetic.get_coil(), operatingPoint, defaults.ambientTemperature);
        imagedModel->setup(magnetic, _wirePerWinding, ohmicLosses.get_current_divider_per_turn().value(), currentDirectionPerWinding,
                           operatingPoint.get_excitations_per_winding()[0].get_frequency());
    }

    // Set up ALBACH model if being used
    if (_magneticFieldStrengthModel == MagneticFieldStrengthModels::ALBACH) {
        auto albach2DModel = std::dynamic_pointer_cast<MagneticFieldStrengthAlbach2DModel>(_model);
        if (albach2DModel) {
            albach2DModel->setupFromMagnetic(magnetic, _wirePerWinding);
        }
    }

    std::vector<ComplexField> complexFieldPerHarmonic;
    std::vector<ComplexField> quadratureComplexFieldPerHarmonic;
    for (double inducingFrequency : inducingFrequencies) {
        ComplexField field;
        field.set_frequency(inducingFrequency);
        complexFieldPerHarmonic.push_back(field);
        quadratureComplexFieldPerHarmonic.push_back(field);
    }

    std::vector<Field> inducedFields;
    if (externalInducedField) {
        inducedFields.push_back(externalInducedField.value());
    }
    else {
        inducedFields = coilMesher.generate_mesh_induced_coil(magnetic, operatingPoint, settings.get_winding_losses_harmonic_tolerance());
        if (_bandedSplit) {
            std::erase_if(inducedFields, [&](const Field& inducedField) { return !in_banded_pass(inducedField.get_frequency()); });
            if (inducedFields.size() != inducingFrequencies.size()) {
                throw HarmonicSelectionMismatchException("Magnetic field: " + std::to_string(inducedFields.size()) + " induced and " +
                                                         std::to_string(inducingFrequencies.size()) + " inducing harmonics in a pass over one cut of the flat turns");
            }
            // ABT #3279: every cut holds a harmonic the field step evaluates, since the split's bands are cut from the field
            // step's own harmonics. A pass with none is that invariant broken.
            if (inducingFrequencies.empty()) {
                throw HarmonicSelectionMismatchException("Magnetic field: the pass over cut " + std::to_string(_bandedGeometry) +
                                                         " of the flat turns has no harmonic the field step evaluates");
            }
            for (size_t harmonicIndex = 0; harmonicIndex < inducedFields.size(); ++harmonicIndex) {
                if (inducedFields[harmonicIndex].get_frequency() != inducingFrequencies[harmonicIndex]) {
                    throw CalculationException(ErrorCode::CALCULATION_ERROR, "Magnetic field: the induced and inducing harmonics of a pass are not the same");
                }
            }
        }
    }

    // The width-resolved "widthsample" points drive the perpendicular-field integral
    // in the Wang proximity model. That kernel is FEM-validated for the gap-fringing
    // regime (a functional gap dominating the field at a flat conductor); for
    // ungapped cores the inter-conductor perpendicular field it integrates lacks the
    // stack self-screening a real conductor stack exhibits and over-predicts, so the
    // lumped legacy path is kept there: strip the samples when no functional gap exists.
    bool hasFunctionalGap = false;
    for (auto& gap : gapping) {
        if (gap.get_type() == GapType::SUBTRACTIVE || gap.get_type() == GapType::ADDITIVE) {
            hasFunctionalGap = true;
            break;
        }
    }
    // ABT #1304: on the neutral path a residual gap IS a source (its wall sheet), and the field it throws on the copper
    // decays over tens of um -- the edge points alone would spread it uniformly across the whole face. Keep the
    // samples there so the perpendicular profile is resolved.
    if (!hasFunctionalGap && !exactFlatInducing) {
        for (auto& inducedField : inducedFields) {
            auto& inducedData = inducedField.get_mutable_data();
            inducedData.erase(std::remove_if(inducedData.begin(), inducedData.end(),
                [](const FieldPoint& point) { return point.get_label() && point.get_label().value() == "widthsample"; }),
                inducedData.end());
        }
    }

    // ABT #2267 (Alf 2026-11-13): the eddy reaction of the solid round turns. A round conductor of radius a in a transverse
    // field H0 answers outside itself as a 2-D dipole, D a^2 H0, with D = 2 J1(ka) / (ka J0(ka)) - 1, k = (1 - j) / delta
    // (the Bessel solution inside matched to the field outside; D -> -j (a/delta)^2 / 4 at low frequency, -> -1 when the
    // wire excludes the field). Neighbours see each other's dipoles, so the field at every turn is solved together:
    // H_s = H0_s + sum_t D_t a_t^2 K(r_s - r_t) H_t. Each crossing is a site of its own; a site acts only in its own region
    // (window, or toroid bore / exterior). Its field at a turn's centre is what that turn's proximity kernel reads, and it
    // is added at every evaluated point, so the Painter draws it too. Hidden evaluation points at the sites ("dipolesite")
    // give H0 there, and are removed from the output.
    struct DipoleSite {
        double x;
        double y;
        double radius;
        size_t windingIndex;
        int64_t turnIndex;
        std::optional<size_t> region;
    };
    std::vector<DipoleSite> dipoleSites;
    double dipoleToroidInnerRadiusSquared = 0;
    double dipoleToroidOuterRadiusSquared = 0;
    if (coreShapeFamily == CoreShapeFamily::T) {
        auto toroidDimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
        dipoleToroidInnerRadiusSquared = toroidDimensions["B"] * toroidDimensions["B"] / 4;
        dipoleToroidOuterRadiusSquared = toroidDimensions["A"] * toroidDimensions["A"] / 4;
    }
    // The ferrite's reply to a dipole is the reply the mesh gives a current there: a dipole is the limit of a pair of
    // opposite currents, so each image the CENTER mesher returns for a unit current at the site (position p'(p), current c)
    // has the image dipole c R^-1 J R m, J = dp'/dp, R the quarter turn. A wall reflection gives (m_n, -m_t); the toroid's
    // Kelvin image R^2/conj(z) gives attenuation (R^2/conj(z)^2) conj(m); a centre line does not move with p and gives nothing.
    // Each image acts where its site acts. The lattice, its cells, its attenuation and the window frame are therefore the
    // mesh's own, under the same settings, and without mirroring there are none.
    const bool toroidRingRegions = coreShapeFamily == CoreShapeFamily::T && settings.get_magnetic_field_mirroring_dimension() >= 1;
    struct DipoleImage {
        double x;
        double y;
        size_t site;
        std::array<double, 4> moment;  // the image's moment per unit site moment, row-major
    };
    std::vector<DipoleImage> dipoleImages;
    std::vector<bool> dipoleSiteReadsTurnPoint;  // per site: H0 is read at an evaluated point of its turn, not at a hidden one
    std::map<std::tuple<int64_t, double, double>, size_t> siteByCrossing;  // (turn, x, y) of each site's crossing
    auto dipole_region_of = [&](double pointX, double pointY) -> std::optional<size_t> {
        if (coreShapeFamily == CoreShapeFamily::T) {
            if (!toroidRingRegions) {
                return static_cast<size_t>(0);
            }
            const double radiusSquared = pointX * pointX + pointY * pointY;
            return static_cast<size_t>(radiusSquared < dipoleToroidInnerRadiusSquared ? 0 : (radiusSquared > dipoleToroidOuterRadiusSquared ? 1 : 2));
        }
        if (multiWindowCore) {
            return window_of_point(pointX, pointY);
        }
        return static_cast<size_t>(0);
    };
    const bool roundReaction = _includeRoundTurnEddyReaction && _magneticFieldStrengthModel != MagneticFieldStrengthModels::DOWELL;
    if (roundReaction && magnetic.get_coil().get_turns_description()) {
        CoilMesherCenterModel dipoleMesher;
        dipoleMesher.axisymmetricWindow = settings.get_magnetic_field_mirroring_neutral_cells() && AxisymmetricWindow::applies(core, magnetic.get_coil());
        const auto turnsForDipoles = magnetic.get_coil().get_turns_description().value();
        for (size_t turnIndex = 0; turnIndex < turnsForDipoles.size(); ++turnIndex) {
            const auto& turn = turnsForDipoles[turnIndex];
            const size_t windingIndex = magnetic.get_mutable_coil().get_winding_index_by_name(turn.get_winding());
            const auto& wire = _wirePerWinding.at(windingIndex);
            if (wire.get_type() != WireType::ROUND) {
                continue;
            }
            if (!wire.get_conducting_diameter()) {
                throw InvalidInputException(ErrorCode::MISSING_DATA, "Round-wire eddy reaction: the wire of turn " + turn.get_name() + " has no conducting diameter");
            }
            const double radius = resolve_dimensional_values(wire.get_conducting_diameter().value()) / 2;
            std::vector<std::vector<double>> crossings = {turn.get_coordinates()};
            const auto additional = turn.get_additional_coordinates();
            if (additional) {
                for (const auto& crossing : additional.value()) {
                    crossings.push_back(crossing);
                }
            }
            for (const auto& crossing : crossings) {
                const size_t site = dipoleSites.size();
                dipoleSites.push_back({crossing[0], crossing[1], radius, windingIndex, static_cast<int64_t>(turnIndex), dipole_region_of(crossing[0], crossing[1])});
                if (mesherToUse && mesherToUse.value() != CoilMesherModels::CENTER) {
                    throw NotImplementedException("Round-wire eddy reaction: the core's reply to a round turn's dipole is taken from the CENTER mesher, but the turns are meshed by " +
                                                  std::string(magic_enum::enum_name(mesherToUse.value())));
                }
                Turn siteTurn = turn;
                siteTurn.set_additional_coordinates(std::nullopt);
                const double step = radius * 1e-4;
                std::array<std::vector<FieldPoint>, 3> meshes;
                for (size_t nudge = 0; nudge < 3; ++nudge) {
                    siteTurn.set_coordinates({crossing[0] + (nudge == 1 ? step : 0.0), crossing[1] + (nudge == 2 ? step : 0.0)});
                    meshes[nudge] = dipoleMesher.generate_mesh_inducing_turn(siteTurn, _wirePerWinding.at(windingIndex), std::nullopt, std::nullopt, core);
                }
                if (meshes[1].size() != meshes[0].size() || meshes[2].size() != meshes[0].size()) {
                    throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Round-wire eddy reaction: the mesh of the crossing of turn " + turn.get_name() +
                                               " changes with a nudge of the crossing; its images cannot be differentiated");
                }
                for (size_t pointIndex = 0; pointIndex < meshes[0].size(); ++pointIndex) {
                    const auto& point = meshes[0][pointIndex].get_point();
                    if (std::hypot(point[0] - crossing[0], point[1] - crossing[1]) < step) {
                        continue;  // the conductor itself
                    }
                    const double jacobian00 = (meshes[1][pointIndex].get_point()[0] - point[0]) / step;
                    const double jacobian10 = (meshes[1][pointIndex].get_point()[1] - point[1]) / step;
                    const double jacobian01 = (meshes[2][pointIndex].get_point()[0] - point[0]) / step;
                    const double jacobian11 = (meshes[2][pointIndex].get_point()[1] - point[1]) / step;
                    const double current = meshes[0][pointIndex].get_value();
                    const std::array<double, 4> moment = {current * jacobian11, -current * jacobian10, -current * jacobian01, current * jacobian00};
                    if (std::abs(moment[0]) + std::abs(moment[1]) + std::abs(moment[2]) + std::abs(moment[3]) < 1e-9 * std::abs(current)) {
                        continue;  // a centre line: it does not follow the site
                    }
                    dipoleImages.push_back({point[0], point[1], site, moment});
                }
            }
        }
        // A site whose crossing already has an evaluated point of its turn (same position, a label that takes the full
        // field) reads that point's H0; only the others get a hidden "dipolesite" point. The induced points are the same
        // at every harmonic, so the first harmonic's decides. Not with resolved flat turns: their cells' field operator is
        // compressed over the evaluated points (FlatTurnCells::operatorTolerance), so it depends on the whole point set,
        // hidden points included, and leaving those out would move the other points' fields within that tolerance.
        dipoleSiteReadsTurnPoint.assign(dipoleSites.size(), false);
        const bool flatCellOperatorOverPoints = parallelCurrentSplit && parallelCurrentSplit->has_flat_turns();
        if (!inducedFields.empty() && !flatCellOperatorOverPoints) {
            for (size_t site = 0; site < dipoleSites.size(); ++site) {
                siteByCrossing.emplace(std::make_tuple(dipoleSites[site].turnIndex, dipoleSites[site].x, dipoleSites[site].y), site);
            }
            for (const auto& point : inducedFields[0].get_data()) {
                if (!point.get_turn_index() || point.get_point().size() < 2) {
                    continue;
                }
                const auto& label = point.get_label();
                if (label && (label.value() == "widthsample" || label.value() == "cellsample")) {
                    continue;
                }
                auto found = siteByCrossing.find(std::make_tuple(static_cast<int64_t>(point.get_turn_index().value()), point.get_point()[0], point.get_point()[1]));
                if (found != siteByCrossing.end()) {
                    dipoleSiteReadsTurnPoint[found->second] = true;
                }
            }
        }
        for (auto& inducedField : inducedFields) {
            auto& inducedData = inducedField.get_mutable_data();
            for (size_t siteIndex = 0; siteIndex < dipoleSites.size(); ++siteIndex) {
                if (dipoleSiteReadsTurnPoint[siteIndex]) {
                    continue;
                }
                const auto& site = dipoleSites[siteIndex];
                FieldPoint point;
                point.set_point({site.x, site.y});
                point.set_value(0);
                point.set_turn_index(site.turnIndex);
                point.set_label("dipolesite");
                inducedData.push_back(point);
            }
        }
    }

    // The screened width-cell model (FlatTurnCells): the resolved flat turns are their cells and face sheets, with the
    // currents the split solved, and each cell gets a "cellsample" point at its centre, where its slab's external field is read.
    const bool flatCellSources = parallelCurrentSplit && parallelCurrentSplit->has_flat_turns();
    if (flatCellSources) {
        if (parallelCurrentSplit->model == ParallelCurrentSplitModel::RING_IMPEDANCE) {
            // The ring's frame: the CENTER mesher's toroid construction under the pure 2-D kernel, as the split solved it.
            if (coreShapeFamily != CoreShapeFamily::T || _magneticFieldStrengthModel != MagneticFieldStrengthModels::BINNS_LAWRENSON ||
                !mesherToUse || mesherToUse.value() != CoilMesherModels::CENTER) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the flat turns were resolved in the toroid's frame, but the field is not "
                                            "the toroid's BINNS_LAWRENSON field on the CENTER mesher");
            }
        }
        else if (!windowBoundaryModel) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the flat turns were resolved in the neutral window frame, but the field model is not MMF_BOUNDARY");
        }
        if (!screeningStrips.empty()) {
            throw NotImplementedException("Width cells: foil screening strips beside resolved flat turns are not implemented");
        }
        if (!externalInducedField) {
            bool anyPointBeforeCells = false;
            for (const auto& inducedField : inducedFields) {
                anyPointBeforeCells = anyPointBeforeCells || !inducedField.get_data().empty();
            }
            for (auto& inducedField : inducedFields) {
                auto& inducedData = inducedField.get_mutable_data();
                // A resolved turn's loss is read off its cell samples alone, so its other surface points are not computed.
                inducedData.erase(std::remove_if(inducedData.begin(), inducedData.end(), [&](const FieldPoint& point) {
                    return point.get_turn_index() && point.get_turn_index().value() >= 0 &&
                           static_cast<size_t>(point.get_turn_index().value()) < parallelCurrentSplit->flatTurnPerTurn.size() &&
                           parallelCurrentSplit->flatTurnPerTurn[static_cast<size_t>(point.get_turn_index().value())].has_value();
                }), inducedData.end());
                // Each cell's two samples, on the conductor's two faces at the cell (the +normal face first): the slab books
                // the mean of the total field along its faces (see build_flat_cell_field_operator, ABT #2528).
                for (const auto& flat : parallelCurrentSplit->single_flat_turns()) {
                    const double normalX = flat.wideAlongX ? -std::sin(flat.angle) : std::cos(flat.angle);
                    const double normalY = flat.wideAlongX ? std::cos(flat.angle) : std::sin(flat.angle);
                    for (size_t cellIndex = 0; cellIndex < flat.cellCentres.size(); ++cellIndex) {
                        if (!flat.cellScreened.at(cellIndex)) {
                            continue;  // an end piece is booked from its own current alone
                        }
                        const auto [lineX, lineY] = flat.position(flat.cellCentres[cellIndex]);
                        for (double side : {1.0, -1.0}) {
                            FieldPoint cellSample;
                            cellSample.set_point(std::vector<double>{lineX + side * normalX * flat.cellHeights.at(cellIndex) / 2, lineY + side * normalY * flat.cellHeights.at(cellIndex) / 2});
                            cellSample.set_label("cellsample");
                            cellSample.set_turn_index(static_cast<int64_t>(flat.turnIndex));
                            cellSample.set_turn_length(turns[flat.turnIndex].get_length());
                            inducedData.push_back(cellSample);
                        }
                    }
                }
            }
            // ABT #2604: a strip no wider than about two skin depths is cut into end pieces from end to end
            // (FlatTurnCells::cut_end_cells_into_pieces); its pieces are booked from their own split currents and have no
            // samples. When every turn is such a strip, the field step has no point to evaluate H at: its H per turn is
            // empty, and the loss step books each turn from its pieces (calculate_flat_cell_losses). The cut checked is the
            // one of the band this pass solves (a split of several cuts is evaluated one cut per pass, ABT #2594): a strip
            // can be pieces from end to end at one band's skin depth and keep full-thickness cells at another's.
            bool anyPointAfterCells = false;
            for (const auto& inducedField : inducedFields) {
                anyPointAfterCells = anyPointAfterCells || !inducedField.get_data().empty();
            }
            if (anyPointBeforeCells && !anyPointAfterCells) {
                for (size_t turnIndex = 0; turnIndex < parallelCurrentSplit->flatTurnPerTurn.size(); ++turnIndex) {
                    if (!parallelCurrentSplit->flatTurnPerTurn[turnIndex]) {
                        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: turn " + std::to_string(turnIndex) +
                                                   " is not resolved into cells, yet the field step has no point left to evaluate");
                    }
                }
                for (const auto& flat : parallelCurrentSplit->single_flat_turns()) {
                    if (std::find(flat.cellScreened.begin(), flat.cellScreened.end(), true) != flat.cellScreened.end()) {
                        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: turn " + std::to_string(flat.turnIndex) +
                                                   " has full-thickness cells, yet the field step has no cell sample left to evaluate");
                    }
                }
                WindingWindowMagneticStrengthFieldPhasorOutput piecesOnlyOutput;
                piecesOnlyOutput.set_field_per_frequency(complexFieldPerHarmonic);
                piecesOnlyOutput.set_quadrature_field_per_frequency(quadratureComplexFieldPerHarmonic);
                piecesOnlyOutput.set_method_used(to_string(_magneticFieldStrengthModel));
                piecesOnlyOutput.set_origin(ResultOrigin::SIMULATION);
                return piecesOnlyOutput;
            }
        }
    }

    // For ALBACH model, we only compute the turns contribution (air coil field).
    // The gap fringing field is handled by whichever fringing effect model is configured
    // (ALBACH or ROSHEN fringing). This allows users to choose their preferred fringing model.
    // ALBACH supports any number of gaps since the fringing is computed separately.
    bool isAlbach = (_magneticFieldStrengthModel == MagneticFieldStrengthModels::ALBACH);
    
    // Use the configured fringing model (default is ROSHEN, can be overridden to ALBACH)
    std::shared_ptr<MagneticFieldStrengthFringingEffectModel> fringingModel = _fringingEffectModel;

    // Gaps too large for Albach's fitted validity range (xi = gapLength / columnDiameter
    // > ~0.2755), routed through the Roshen conformal model per induced point instead.
    std::vector<CoreGap> albachOutOfRangeGaps;
    MagneticFieldStrengthRoshenModel albachFallbackRoshenModel;

    if (_magneticFieldStrengthFringingEffectModel == MagneticFieldStrengthFringingEffectModels::ALBACH) {
        if (includeFringing) {
            for (auto& gap : gapping) {
                if (gap.get_coordinates().value()[0] < 0) {
                    continue;
                }
                // ABT #832: only functional (SUBTRACTIVE/ADDITIVE) gaps fringe.
                // A RESIDUAL gap is a ground mating surface a few um long; its
                // conformal near-field sampled at a surface point mm away is a
                // modelling artifact, not physics (same doctrine as the
                // width-sample gate below). With residual-gap fringing included
                // a 12-turn P-core read R_ac/R_dc 2.63 at 1 MHz where OMFEM
                // gives 1.263 -- excluding it lands at 1.25.
                if (gap.get_type() != GapType::SUBTRACTIVE && gap.get_type() != GapType::ADDITIVE) {
                    continue;
                }
                // ABT #832 (FEM-arbitrated 2026-08-20): the equivalent-current
                // construction is NOT used, for two independent reasons.
                //  1. Albach's fitted current polynomial (Abb. 9.5) is stated
                //     accurate only for xi = lg/(2rc) < 0.2 and its denominator
                //     has a pole at xi ~ 0.2755; the old validity gate
                //     (denominator > 0) admitted xi up to the pole, where the
                //     equivalent current diverges (ETD24, 2 mm gap, xi = 0.253:
                //     I_eq = 60x the gap MMF -> R_ac/R_dc 53 vs FEM 1.44 at
                //     100 kHz).
                //  2. Even inside the fit's validity the construction needs the
                //     book's full boundary-value treatment (Sect. 9.1.3: the
                //     loop's images in the core) to mean anything; feeding the
                //     equivalent point as a bare wire carrying I = H_g*lg/0.25
                //     (= 4x the gap MMF at small xi) over-predicts fringing
                //     proximity loss 6-9x on an IN-validity gap (ETD24,
                //     0.5 mm gap, xi = 0.063, vs OMFEM).
                // Until the faithful axisymmetric treatment exists, every gap is
                // routed through the Roshen conformal per-point model below --
                // the same path the out-of-validity gaps already took -- which
                // matches OMFEM within 16-35% on the same geometry. Every harmonic
                // gets this gap's field, sized by its own magnetizing flux (ABT #1463).
                albachOutOfRangeGaps.push_back(gap);
            }
        }
    }

    // The field of the turns, summed once for every harmonic. The mesher places each turn's
    // filaments identically at every harmonic and gives filament j of winding w the current
    // base_j * a_w(h): its mesh weight, its turn's current divider and its winding's direction,
    // times the winding's amplitude at that harmonic. Every point-pair kernel is linear in that
    // current and takes no frequency, so winding w's field at an induced point is its anchor
    // filament's current at harmonic h times its field with unit anchor current, and the
    // induced x inducing kernel sum -- the whole cost for a winding of many turns -- runs once
    // instead of once per harmonic. Both properties are checked on the mesh, not assumed: a mesh that breaks either
    // throws. Built on first use: the ALBACH model sums its own way and never needs it. The sums
    // per unit current depend only on the mesh, so they are kept between calls (bounded by
    // Settings::magnetic_field_turn_sums_cache_bytes): re-evaluating a part skips the kernel sum.
    struct TurnFieldSums {
        // Per induced point (in inducedFields order), per winding: (Hx, Hy) of that winding's
        // turns with its anchor filament carrying unit current.
        std::vector<std::vector<std::pair<double, double>>> fieldPerInducedPointPerWinding;
        // Per harmonic, per winding: the anchor filament's current at that harmonic.
        std::vector<std::vector<double>> scalePerHarmonicPerWinding;
        // Per induced point: the fields through foil strips (ABT #1645), with unit anchor current, transmitted per
        // harmonic where they are used. Empty without foil.
        std::vector<std::vector<ScreenedFieldSum>> screenedPerInducedPoint;
    };
    std::optional<TurnFieldSums> turnFieldSums;
    // From the one scan of the inducing mesh that build_turn_field_sums makes: the indices of the turn points that are
    // conductors, not images (the window's net ampere-turns sum them), and of the points that are not turns (the
    // per-induced-point loop sums them).
    std::vector<size_t> conductorPoints;
    std::vector<size_t> nonTurnPoints;
    auto build_turn_field_sums = [&]() -> TurnFieldSums {
        size_t numberHarmonics = inducingValues.size();
        size_t numberWindings = magnetic.get_coil().get_functional_description().size();
        // ABT #1314: the turns are summed per current group -- a winding, or each strand of a winding split between parallels.
        const size_t numberGroups = numberCurrentGroups;

        // The turn filaments: the mesh holds its points once, so every harmonic has the same filaments in the same order.
        std::vector<size_t> turnPoints;
        conductorPoints.clear();
        nonTurnPoints.clear();
        for (size_t pointIndex = 0; pointIndex < inducingPoints.size(); ++pointIndex) {
            if (inducingPoints[pointIndex].get_turn_index()) {
                turnPoints.push_back(pointIndex);
                // Read in place: get_label() copies the string.
                const auto& label = mas_access::label_ref(inducingPoints[pointIndex]);
                if (!is_image_label(label)) {
                    conductorPoints.push_back(pointIndex);
                }
            }
            else {
                nonTurnPoints.push_back(pointIndex);
            }
        }
        size_t numberPositions = turnPoints.size();
        std::vector<size_t> groupPerPosition(numberPositions);
        for (size_t position = 0; position < numberPositions; ++position) {
            groupPerPosition[position] = groupPerTurn[static_cast<size_t>(inducingPoints[turnPoints[position]].get_turn_index().value())];
        }
        auto value_at = [&](size_t harmonicIndex, size_t position) {
            return inducingValues[harmonicIndex][turnPoints[position]];
        };

        // The induced points must also be the same at every harmonic.
        const auto& inducedData = inducedFields[0].get_data();
        for (size_t harmonicIndex = 1; harmonicIndex < inducedFields.size(); ++harmonicIndex) {
            const auto& data = inducedFields[harmonicIndex].get_data();
            if (data.size() != inducedData.size()) {
                throw CalculationException(ErrorCode::CALCULATION_ERROR, "Magnetic field: the induced mesh has a different number of points at harmonic " + std::to_string(harmonicIndex));
            }
            for (size_t pointIndex = 0; pointIndex < data.size(); ++pointIndex) {
                if (data[pointIndex].get_point() != inducedData[pointIndex].get_point() || data[pointIndex].get_turn_index() != inducedData[pointIndex].get_turn_index() ||
                    data[pointIndex].get_label() != inducedData[pointIndex].get_label()) {
                    throw CalculationException(ErrorCode::CALCULATION_ERROR, "Magnetic field: induced point " + std::to_string(pointIndex) + " moves between harmonics");
                }
            }
        }

        // What the sum depends on besides the currents.
        TurnSumsKey key;
        auto add_point = [&key](const FieldPoint& point) {
            const auto& coordinates = point.get_point();
            key.numbers.push_back(static_cast<double>(coordinates.size()));
            key.numbers.insert(key.numbers.end(), coordinates.begin(), coordinates.end());
            for (const auto& optionalNumber : {point.get_turn_index() ? std::optional<double>(static_cast<double>(point.get_turn_index().value())) : std::nullopt,
                                               point.get_turn_length(), point.get_rotation()}) {
                key.numbers.push_back(optionalNumber ? 1 : 0);
                key.numbers.push_back(optionalNumber.value_or(0));
            }
            key.strings.push_back(point.get_label() ? "1" + point.get_label().value() : "0");
        };
        key.numbers = {static_cast<double>(_magneticFieldStrengthModel), multiWindowCore ? 1.0 : 0.0, windowBoundaryModel ? 1.0 : 0.0, exactFlatInducing ? 1.0 : 0.0,
                       axisymmetricWindow ? 1.0 : 0.0, axisymmetricWindow ? axisymmetricWindow->post_radius() : 0.0, axisymmetricWindow ? axisymmetricWindow->outer_radius() : 0.0,
                       axisymmetricWindow ? axisymmetricWindow->bottom() : 0.0, axisymmetricWindow ? axisymmetricWindow->top() : 0.0, coreColumnWidth, coreWidth,
                       static_cast<double>(coreShapeFamily), _model->_windingWindowBreadth, static_cast<double>(numberWindings), static_cast<double>(numberGroups)};
        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
            json wireJson;
            to_json(wireJson, _wirePerWinding[windingIndex]);
            key.strings.push_back(wireJson.dump());
            key.numbers.push_back(_wireMaxOuterWidth[windingIndex]);
            key.numbers.push_back(_wireMaxOuterHeight[windingIndex]);
        }
        key.numbers.push_back(static_cast<double>(numberPositions));
        for (size_t position = 0; position < numberPositions; ++position) {
            add_point(inducingPoints[turnPoints[position]]);
            key.numbers.push_back(static_cast<double>(groupPerPosition[position]));
        }
        key.numbers.push_back(static_cast<double>(inducedData.size()));
        for (const auto& inducedPoint : inducedData) {
            add_point(inducedPoint);
        }
        // The resolved flat turns are left out of the sum.
        key.numbers.push_back(flatCellSources ? static_cast<double>(parallelCurrentSplit->single_flat_turns().size()) : 0.0);
        if (flatCellSources) {
            for (const auto& flat : parallelCurrentSplit->single_flat_turns()) {
                key.numbers.push_back(static_cast<double>(flat.turnIndex));
            }
        }
        // The gap slots' reply depends on the gaps (ABT #2384).
        key.numbers.push_back(slotCorrection ? static_cast<double>(slotCorrection->mouths.size()) : 0.0);
        if (slotCorrection) {
            for (const auto& mouth : slotCorrection->mouths) {
                key.numbers.insert(key.numbers.end(), {mouth.wallX, mouth.cornerY, mouth.width, mouth.towardsWindow, mouth.alongSlot, mouth.atWindowCorner ? 1.0 : 0.0});
            }
        }
        key.numbers.push_back(ringSlotCorrection ? static_cast<double>(ringSlotCorrection->mouths.size()) : 0.0);
        if (ringSlotCorrection) {
            for (const auto& mouth : ringSlotCorrection->mouths) {
                key.numbers.insert(key.numbers.end(), {mouth.wallX, mouth.cornerY, mouth.width, mouth.towardsWindow, mouth.alongSlot, mouth.atWindowCorner ? 1.0 : 0.0});
            }
        }
        key.numbers.push_back(static_cast<double>(screeningStrips.size()));
        for (const auto& strip : screeningStrips) {
            key.numbers.insert(key.numbers.end(), {strip.centreX, strip.centreY, strip.tangentX, strip.tangentY, strip.width, strip.thickness,
                                                   static_cast<double>(strip.windingIndex), static_cast<double>(strip.turnIndex)});
        }
        size_t keyHash = hash_turn_sums_key(key);

        // The anchor currents of this operating point, per harmonic and winding.
        auto scales_for = [&](const std::vector<std::optional<size_t>>& anchorPerWinding) {
            std::vector<std::vector<double>> scalePerHarmonicPerWinding(numberHarmonics, std::vector<double>(numberGroups, 0.0));
            for (size_t harmonicIndex = 0; harmonicIndex < numberHarmonics; ++harmonicIndex) {
                for (size_t windingIndex = 0; windingIndex < numberGroups; ++windingIndex) {
                    if (anchorPerWinding[windingIndex]) {
                        scalePerHarmonicPerWinding[harmonicIndex][windingIndex] = value_at(harmonicIndex, anchorPerWinding[windingIndex].value());
                    }
                }
            }
            return scalePerHarmonicPerWinding;
        };
        // Do this operating point's currents stand to the anchors as the stored ones did?
        auto currents_fit = [&](const TurnSumsEntry& entry) {
            for (size_t position = 0; position < numberPositions; ++position) {
                const auto& anchor = entry.anchorPerWinding[groupPerPosition[position]];
                for (size_t harmonicIndex = 0; harmonicIndex < numberHarmonics; ++harmonicIndex) {
                    double actual = value_at(harmonicIndex, position);
                    double expected = anchor ? entry.relativeCurrentPerPosition[position] * value_at(harmonicIndex, anchor.value()) : 0.0;
                    if (!currents_agree(actual, expected)) {
                        return false;
                    }
                }
            }
            return true;
        };

        size_t cacheLimit = settings.get_magnetic_field_turn_sums_cache_bytes();
        auto& cache = turn_sums_cache();
        if (cacheLimit > 0) {
            std::lock_guard<std::mutex> lock(cache.mutex);
            for (auto entry = cache.entries.begin(); entry != cache.entries.end(); ++entry) {
                if (entry->hash != keyHash || !(entry->key == key)) {
                    continue;
                }
                if (currents_fit(*entry)) {
                    cache.entries.splice(cache.entries.begin(), cache.entries, entry);
                    ++cache.hits;
                    return {entry->unitFieldPerInducedPointPerWinding, scales_for(entry->anchorPerWinding), entry->screenedPerInducedPoint};
                }
                // Same mesh, currents distributed differently: summed afresh and replaced below.
                cache.bytes -= entry->bytes;
                cache.entries.erase(entry);
                break;
            }
            ++cache.misses;
        }

        // Per winding: the filament and harmonic carrying its largest current. Every harmonic's
        // currents must be proportional to that harmonic's.
        TurnSumsEntry entry;
        entry.hash = keyHash;
        entry.anchorPerWinding.assign(numberGroups, std::nullopt);
        entry.relativeCurrentPerPosition.assign(numberPositions, 0.0);
        std::vector<size_t> referenceHarmonicPerWinding(numberGroups, 0);
        for (size_t windingIndex = 0; windingIndex < numberGroups; ++windingIndex) {
            double largest = 0;
            for (size_t harmonicIndex = 0; harmonicIndex < numberHarmonics; ++harmonicIndex) {
                for (size_t position = 0; position < numberPositions; ++position) {
                    if (groupPerPosition[position] == windingIndex && std::abs(value_at(harmonicIndex, position)) > largest) {
                        largest = std::abs(value_at(harmonicIndex, position));
                        referenceHarmonicPerWinding[windingIndex] = harmonicIndex;
                        entry.anchorPerWinding[windingIndex] = position;
                    }
                }
            }
        }
        for (size_t position = 0; position < numberPositions; ++position) {
            const auto& anchor = entry.anchorPerWinding[groupPerPosition[position]];
            if (anchor) {
                size_t reference = referenceHarmonicPerWinding[groupPerPosition[position]];
                entry.relativeCurrentPerPosition[position] = value_at(reference, position) / value_at(reference, anchor.value());
            }
        }
        if (!currents_fit(entry)) {
            throw CalculationException(ErrorCode::CALCULATION_ERROR, "Magnetic field: the currents of a winding's turn filaments are not proportional across harmonics, "
                                       "so one field sum cannot serve every harmonic");
        }

        // The kernel sum with unit anchor current, with the same exclusions the per-harmonic
        // loop applies to a turn.
        entry.unitFieldPerInducedPointPerWinding.assign(inducedData.size(), std::vector<std::pair<double, double>>(numberGroups, {0.0, 0.0}));
        entry.screenedPerInducedPoint.assign(inducedData.size(), {});
        // ABT #1645: everything the double loop reads, read once. The FieldPoint getters copy their optionals (the label
        // string among them) and the wire dimensions go through resolve_dimensional_values; per pair that was a third of
        // the time. Under BINNS_LAWRENSON the kernel itself is evaluated here with the conductor's precomputed
        // RectangleFieldKernel or the filament formula, exactly as get_magnetic_field_strength_components_between_two_points
        // does for an unrotated conductor; any other model, or a rotated conductor, goes through the model as before.
        struct InducingSource {
            const FieldPoint* point;
            double x;
            double y;
            double value;
            int64_t turnIndex;
            size_t windingIndex;
            size_t groupIndex;
            bool isImage;
            bool rotated;
            // On a toroid (mirrored), where the source acts and whether it is a conductor or the core's reply to one.
            ToroidRegion toroidRegion = ToroidRegion::EVERYWHERE;
            bool toroidReply = false;
            // On a multi-window core, the window the source belongs to (none: a return conductor outside the core).
            std::optional<size_t> window = std::nullopt;
        };
        // A toroid's ring splits the plane into the bore and the outside, each seeing only its own sources (see
        // CoilMesherCenterModel::generate_mesh_inducing_turn). Inside the ferrite (mu -> inf) no turn source acts.
        double toroidInnerRadiusSquared = 0;
        double toroidOuterRadiusSquared = 0;
        if (coreShapeFamily == CoreShapeFamily::T) {
            auto toroidDimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
            toroidInnerRadiusSquared = toroidDimensions["B"] * toroidDimensions["B"] / 4;
            toroidOuterRadiusSquared = toroidDimensions["A"] * toroidDimensions["A"] / 4;
        }
        auto toroid_region_of = [&](double pointX, double pointY) {
            double radiusSquared = pointX * pointX + pointY * pointY;
            if (radiusSquared < toroidInnerRadiusSquared) {
                return ToroidRegion::BORE;
            }
            if (radiusSquared > toroidOuterRadiusSquared) {
                return ToroidRegion::EXTERIOR;
            }
            return ToroidRegion::FERRITE;
        };
        std::vector<InducingSource> sources;
        sources.reserve(numberPositions);
        // Each source point as the kernels read it: the mesh point carrying its value at its winding's reference harmonic.
        // Room for every position is made once, so the sources' pointers into it stay valid.
        std::vector<FieldPoint> sourcePoints;
        sourcePoints.reserve(numberPositions);
        for (size_t position = 0; position < numberPositions; ++position) {
            size_t groupIndex = groupPerPosition[position];
            if (!entry.anchorPerWinding[groupIndex]) {
                continue;
            }
            // A resolved flat turn is its cells and face sheets (summed below), not one rectangle.
            if (flatCellSources && parallelCurrentSplit->flatTurnPerTurn[static_cast<size_t>(inducingPoints[turnPoints[position]].get_turn_index().value())]) {
                continue;
            }
            size_t reference = referenceHarmonicPerWinding[groupIndex];
            sourcePoints.push_back(inducingPoints[turnPoints[position]]);
            sourcePoints.back().set_value(inducingValues[reference][turnPoints[position]]);
            const auto& inducingFieldPoint = sourcePoints.back();
            const auto label = inducingFieldPoint.get_label();
            sources.push_back({&inducingFieldPoint, inducingFieldPoint.get_point()[0], inducingFieldPoint.get_point()[1], inducingFieldPoint.get_value(),
                               inducingFieldPoint.get_turn_index().value(), windingIndexPerTurn[static_cast<size_t>(inducingFieldPoint.get_turn_index().value())], groupIndex,
                               is_image_label(label),
                               inducingFieldPoint.get_rotation().has_value()});
            sources.back().window = window_of_label(label);
            if (label) {
                const std::string& text = label.value();
                if (text == toroidBoreConductorLabel || text == toroidBoreReplyLabel) {
                    sources.back().toroidRegion = ToroidRegion::BORE;
                }
                else if (text == toroidExteriorConductorLabel || text == toroidExteriorReplyLabel) {
                    sources.back().toroidRegion = ToroidRegion::EXTERIOR;
                }
                sources.back().toroidReply = text == toroidBoreReplyLabel || text == toroidExteriorReplyLabel;
            }
        }
        const bool binnsLawrensonKernel = _magneticFieldStrengthModel == MagneticFieldStrengthModels::BINNS_LAWRENSON;
        std::vector<std::optional<RectangleFieldKernel>> rectangleKernelPerWinding(numberWindings);
        std::vector<double> roundRadiusSquaredPerWinding(numberWindings, 0.0);
        if (binnsLawrensonKernel) {
            for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                const auto& wire = _wirePerWinding[windingIndex];
                if (wire.get_type() != WireType::ROUND && wire.get_type() != WireType::LITZ) {
                    const double halfWidth = resolve_dimensional_values(wire.get_conducting_width().value()) / 2;
                    const double halfHeight = resolve_dimensional_values(wire.get_conducting_height().value()) / 2;
                    rectangleKernelPerWinding[windingIndex] = RectangleFieldKernel(halfWidth, halfHeight);
                }
                else {
                    double wireRadius = _wireMaxOuterWidth[windingIndex] / 2;
                    roundRadiusSquaredPerWinding[windingIndex] = wireRadius * wireRadius;
                }
            }
        }
        for (size_t inducedIndex = 0; inducedIndex < inducedData.size(); ++inducedIndex) {
            const auto& inducedFieldPoint = inducedData[inducedIndex];
            const auto inducedLabel = inducedFieldPoint.get_label();
            const auto inducedTurnIndex = inducedFieldPoint.get_turn_index();
            // Width samples receive no turn field (the fringing-only rule of the loop below).
            // The #182 exclusion guards against FILAMENT stand-ins for neighbouring flat conductors. On the neutral
            // (MMF_BOUNDARY) path each neighbour is one exact Binns-Lawrenson rectangle and the sample's own conductor
            // is skipped, so the samples take the complete field: turns, images and wall sources (ABT #1304).
            if (!exactFlatInducing && inducedLabel && inducedLabel.value() == "widthsample") {
                continue;
            }
            bool inducedPointInsideCore = is_inside_core(inducedFieldPoint, coreColumnWidth, coreWidth, coreShapeFamily);
            if (!inducedTurnIndex && inducedPointInsideCore) {
                continue;
            }
            const double inducedX = inducedFieldPoint.get_point()[0];
            const double inducedY = inducedFieldPoint.get_point()[1];
            auto& fieldPerWinding = entry.unitFieldPerInducedPointPerWinding[inducedIndex];
            // Multi-window core (ABT #2267): the mu -> inf core screens the windows from each other and from the outside, so
            // a source acts only in its own window (its images included, wherever they fall); one outside the core only there.
            const std::optional<size_t> inducedWindow = multiWindowCore ? window_of_point(inducedX, inducedY) : std::nullopt;
            for (const auto& source : sources) {
                if (multiWindowCore && source.window != inducedWindow) {
                    continue;
                }
                // A turn's own field is the skin model's. On the neutral path its IMAGES are not: they are the core's
                // reply to it, and next to a wall they are most of the field the turn sees (ABT #1304).
                if (source.toroidRegion != ToroidRegion::EVERYWHERE && source.toroidRegion != toroid_region_of(inducedX, inducedY)) {
                    continue;
                }
                // Likewise a toroid's reply to the turn itself (its Kelvin image in the nearer wall) is field the turn sees.
                bool inducingIsOwnImage = (windowBoundaryModel && source.isImage) || source.toroidReply;
                if (inducedTurnIndex && inducedTurnIndex.value() == source.turnIndex && !inducingIsOwnImage) {
                    if (axisymmetricWindow && binnsLawrensonKernel && !rectangleKernelPerWinding[source.windingIndex]) {
                        // Except a ring's curvature, which puts a mean field across its own section (ABT #3603): the post
                        // and outer wall answer the whole ring, this part included.
                        fieldPerWinding[source.groupIndex].second += AxisymmetricWindow::ring_own_mean_field(source.value, source.x, std::sqrt(roundRadiusSquaredPerWinding[source.windingIndex]));
                    }
                    continue;
                }
                double inducedFieldX;
                double inducedFieldY;
                if (binnsLawrensonKernel && !source.rotated) {
                    if (rectangleKernelPerWinding[source.windingIndex]) {
                        std::tie(inducedFieldX, inducedFieldY) = rectangleKernelPerWinding[source.windingIndex]->field(inducedX - source.x, inducedY - source.y, source.value);
                        if (axisymmetricWindow) {
                            const auto& kernel = rectangleKernelPerWinding[source.windingIndex].value();
                            auto [curvatureX, curvatureY] = axisymmetric_rectangle_curvature_field(source.value, source.x, source.y, kernel.a, kernel.b, 0.0,
                                                                                                   inducedX, inducedY);
                            inducedFieldX += curvatureX;
                            inducedFieldY += curvatureY;
                        }
                    }
                    else {
                        // The filament with its uniform-density interior, as in the model.
                        double distanceX = source.x - inducedX;
                        double distanceY = source.y - inducedY;
                        double squaredDistance = distanceY * distanceY + distanceX * distanceX;
                        if (axisymmetricWindow && squaredDistance > roundRadiusSquaredPerWinding[source.windingIndex]) {
                            std::tie(inducedFieldX, inducedFieldY) = axisymmetric_ring_field(source.value, source.x, source.y, inducedX, inducedY);
                        }
                        else {
                            double divisor = 2 * std::numbers::pi * std::max(squaredDistance, roundRadiusSquaredPerWinding[source.windingIndex]);
                            inducedFieldX = -source.value * distanceY / divisor;
                            inducedFieldY = source.value * distanceX / divisor;
                        }
                    }
                }
                else {
                    std::tie(inducedFieldX, inducedFieldY) = _model->get_magnetic_field_strength_components_between_two_points(*source.point, inducedFieldPoint, source.windingIndex);
                }
                if (std::isnan(inducedFieldX) || std::isnan(inducedFieldY)) {
                    throw NaNResultException("NaN found in magnetic field calculation");
                }
                if (!screeningStrips.empty()) {
                    // ABT #1645: a real turn never screens itself (its own filaments may sit off its centre line);
                    // an image is a different source, which its turn's strip does screen.
                    std::optional<int64_t> sourceTurn;
                    if (!source.isImage) {
                        sourceTurn = source.turnIndex;
                    }
                    auto crossed = strips_between(screeningStrips, source.x, source.y, inducedX, inducedY, sourceTurn, inducedTurnIndex);
                    if (!crossed.empty()) {
                        add_screened(entry.screenedPerInducedPoint[inducedIndex], source.groupIndex, std::move(crossed), inducedFieldX, inducedFieldY);
                        continue;
                    }
                }
                fieldPerWinding[source.groupIndex].first += inducedFieldX;
                fieldPerWinding[source.groupIndex].second += inducedFieldY;
            }
        }
        if (slotCorrection) {
            // ABT #2384: per current group, the gap slots' reply to its conductors (their images' complement at the mouths).
            // It is the core's reply, so every turn sees it, its own group's included, as it sees its own images.
            const size_t numberPieces = slotCorrection->number_pieces();
            std::vector<std::vector<double>> pieceCurrentsPerGroup(numberGroups, std::vector<double>(numberPieces, 0.0));
            std::vector<bool> groupHasSources(numberGroups, false);
            for (const auto& source : sources) {
                if (source.isImage) {
                    continue;
                }
                // Averaged over the conductor's section (its wire, turned as the turn is).
                const auto& wire = _wirePerWinding[source.windingIndex];
                const bool round = wire.get_type() == WireType::ROUND || wire.get_type() == WireType::LITZ;
                double halfWidth = 0;
                double halfHeight = 0;
                if (!round) {
                    if (!wire.get_conducting_width() || !wire.get_conducting_height()) {
                        throw InvalidInputException(ErrorCode::MISSING_DATA, "Gap slots: a flat wire has no conducting width or height");
                    }
                    halfWidth = resolve_dimensional_values(wire.get_conducting_width().value()) / 2;
                    halfHeight = resolve_dimensional_values(wire.get_conducting_height().value()) / 2;
                }
                const double angle = source.point->get_rotation().value_or(0.0) / 180 * std::numbers::pi;
                const auto currents = slotCorrection->currents_over_section(source.x, source.y, halfWidth, halfHeight, angle, round, _wireMaxOuterWidth[source.windingIndex] / 2);
                for (size_t piece = 0; piece < numberPieces; ++piece) {
                    pieceCurrentsPerGroup[source.groupIndex][piece] += source.value * currents[piece];
                }
                groupHasSources[source.groupIndex] = true;
            }
            for (size_t inducedIndex = 0; inducedIndex < inducedData.size(); ++inducedIndex) {
                const auto& inducedFieldPoint = inducedData[inducedIndex];
                const auto inducedLabel = inducedFieldPoint.get_label();
                if (!exactFlatInducing && inducedLabel && inducedLabel.value() == "widthsample") {
                    continue;
                }
                if (!inducedFieldPoint.get_turn_index() && is_inside_core(inducedFieldPoint, coreColumnWidth, coreWidth, coreShapeFamily)) {
                    continue;
                }
                if (screeningStrips.empty()) {
                    // Nothing screens: the field is linear in the piece currents, so each piece's (imaged) field is taken
                    // once per point and every group's is its currents' sum of them.
                    const auto basis = slotCorrection->point_basis(inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1]);
                    for (size_t groupIndex = 0; groupIndex < numberGroups; ++groupIndex) {
                        if (!groupHasSources[groupIndex]) {
                            continue;
                        }
                        auto [fieldX, fieldY] = slotCorrection->combine(basis, pieceCurrentsPerGroup[groupIndex]);
                        entry.unitFieldPerInducedPointPerWinding[inducedIndex][groupIndex].first += fieldX;
                        entry.unitFieldPerInducedPointPerWinding[inducedIndex][groupIndex].second += fieldY;
                    }
                    continue;
                }
                // Behind foil: what a strip screens depends on the sheet and the point only, so each piece of unit current
                // is screened once per point and every group takes its currents' share of the unscreened and screened parts.
                std::vector<std::pair<double, double>> unscreenedPerPiece(numberPieces, {0.0, 0.0});
                std::vector<std::vector<ScreenedFieldSum>> screenedPerPiece(numberPieces);
                for (size_t piece = 0; piece < numberPieces; ++piece) {
                    auto [fieldX, fieldY] = slotCorrection->field_screened_piece(piece, inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1],
                                                                                 screeningStrips, inducedFieldPoint.get_turn_index(), screenedPerPiece[piece]);
                    unscreenedPerPiece[piece] = {fieldX, fieldY};
                }
                for (size_t groupIndex = 0; groupIndex < numberGroups; ++groupIndex) {
                    if (!groupHasSources[groupIndex]) {
                        continue;
                    }
                    for (size_t piece = 0; piece < numberPieces; ++piece) {
                        const double current = pieceCurrentsPerGroup[groupIndex][piece];
                        if (current == 0) {
                            continue;
                        }
                        entry.unitFieldPerInducedPointPerWinding[inducedIndex][groupIndex].first += current * unscreenedPerPiece[piece].first;
                        entry.unitFieldPerInducedPointPerWinding[inducedIndex][groupIndex].second += current * unscreenedPerPiece[piece].second;
                        for (const auto& part : screenedPerPiece[piece]) {
                            add_screened(entry.screenedPerInducedPoint[inducedIndex], groupIndex, std::vector<uint32_t>(part.strips), current * part.fieldX,
                                         current * part.fieldY);
                        }
                    }
                }
            }
        }
        if (axisymmetricWindow) {
            // The post face and the outer wall of a round-post window: per current group, the correction field that
            // cancels the tangential H its rings (with their plate images) leave on the two cylinders. It is the core's
            // reply, so every turn sees it, its own group's included, as it sees its own images.
            // With foil, each group's correction is split by wall: the post face's reply is screened by the strips
            // between the point and the post at its height, the outer wall's by those between it and the outer wall.

            std::vector<AxisymmetricWindow::Correction> correctionPerGroup(numberGroups);
            std::vector<bool> groupHasSources(numberGroups, false);
            // The gap slots' reply to the round turns' currents, per group and mouth piece (ABT #3603).
            Eigen::MatrixXd slotPieceCurrentsPerGroup = Eigen::MatrixXd::Zero(ringSlotCorrection ? ringSlotCorrection->number_pieces() : 0, numberGroups);
            {
                std::vector<AxisymmetricWindow::WallMismatch> mismatchPerGroup(numberGroups, axisymmetricWindow->empty_mismatch());
                for (const auto& source : sources) {
                    if (source.isImage) {
                        continue;
                    }
                    axisymmetricWindow->add_ring(mismatchPerGroup[source.groupIndex], source.value, source.x, source.y);
                    groupHasSources[source.groupIndex] = true;
                    const auto wireType = _wirePerWinding[source.windingIndex].get_type();
                    if (ringSlotCorrection && (wireType == WireType::ROUND || wireType == WireType::LITZ)) {
                        slotPieceCurrentsPerGroup.col(source.groupIndex) += source.value * ringSlotCorrection->currents_per_ampere(source.x, source.y);
                    }
                }
                for (size_t groupIndex = 0; groupIndex < numberGroups; ++groupIndex) {
                    if (groupHasSources[groupIndex]) {
                        correctionPerGroup[groupIndex] = axisymmetricWindow->solve(mismatchPerGroup[groupIndex]);
                    }
                }
            }
            for (size_t inducedIndex = 0; inducedIndex < inducedData.size(); ++inducedIndex) {
                const auto& inducedFieldPoint = inducedData[inducedIndex];
                const auto inducedLabel = inducedFieldPoint.get_label();
                if (!exactFlatInducing && inducedLabel && inducedLabel.value() == "widthsample") {
                    continue;
                }
                if (!inducedFieldPoint.get_turn_index() && is_inside_core(inducedFieldPoint, coreColumnWidth, coreWidth, coreShapeFamily)) {
                    continue;
                }
                const double inducedX = inducedFieldPoint.get_point()[0];
                const double radius = std::abs(inducedX);
                if (!axisymmetricWindow->contains(radius, inducedFieldPoint.get_point()[1])) {
                    continue;
                }
                const double inducedY = inducedFieldPoint.get_point()[1];
                const auto basis = axisymmetricWindow->basis_at(radius, inducedY);
                auto& fieldPerWinding = entry.unitFieldPerInducedPointPerWinding[inducedIndex];
                std::vector<uint32_t> crossedToPost;
                std::vector<uint32_t> crossedToOuter;
                if (!screeningStrips.empty()) {
                    const double side = inducedX < 0 ? -1.0 : 1.0;
                    const auto inducedTurnIndex = inducedFieldPoint.get_turn_index();
                    crossedToPost = strips_between(screeningStrips, side * axisymmetricWindow->post_radius(), inducedY, inducedX, inducedY, std::nullopt, inducedTurnIndex);
                    crossedToOuter = strips_between(screeningStrips, side * axisymmetricWindow->outer_radius(), inducedY, inducedX, inducedY, std::nullopt, inducedTurnIndex);
                }
                const bool behindFoil = !crossedToPost.empty() || !crossedToOuter.empty();
                Eigen::Matrix2Xd slotFieldPerGroup;
                std::vector<AxisymmetricWindow::WallParts> slotPartsPerGroup;
                if (ringSlotCorrection && behindFoil) {
                    slotPartsPerGroup = ringSlotCorrection->fields_by_wall(axisymmetricWindow.value(), basis, radius, inducedY, slotPieceCurrentsPerGroup);
                }
                else if (ringSlotCorrection) {
                    slotFieldPerGroup = ringSlotCorrection->piece_fields(axisymmetricWindow.value(), basis, radius, inducedY) * slotPieceCurrentsPerGroup;
                }
                for (size_t groupIndex = 0; groupIndex < numberGroups; ++groupIndex) {
                    if (!groupHasSources[groupIndex]) {
                        continue;
                    }
                    if (behindFoil) {
                        auto parts = AxisymmetricWindow::correction_field_by_wall(correctionPerGroup[groupIndex], basis);
                        if (ringSlotCorrection) {
                            const auto& slotParts = slotPartsPerGroup[groupIndex];
                            parts.post.first += slotParts.post.first;
                            parts.post.second += slotParts.post.second;
                            parts.outer.first += slotParts.outer.first;
                            parts.outer.second += slotParts.outer.second;
                        }
                        for (const auto& [part, crossed] : {std::pair{parts.post, &crossedToPost}, std::pair{parts.outer, &crossedToOuter}}) {
                            const double partX = inducedX < 0 ? -part.first : part.first;
                            if (crossed->empty()) {
                                fieldPerWinding[groupIndex].first += partX;
                                fieldPerWinding[groupIndex].second += part.second;
                            }
                            else {
                                add_screened(entry.screenedPerInducedPoint[inducedIndex], groupIndex, std::vector<uint32_t>(*crossed), partX, part.second);
                            }
                        }
                        continue;
                    }
                    auto [correctionR, correctionZ] = AxisymmetricWindow::correction_field(correctionPerGroup[groupIndex], basis);
                    if (ringSlotCorrection) {
                        correctionR += slotFieldPerGroup(0, groupIndex);
                        correctionZ += slotFieldPerGroup(1, groupIndex);
                    }
                    fieldPerWinding[groupIndex].first += inducedX < 0 ? -correctionR : correctionR;
                    fieldPerWinding[groupIndex].second += correctionZ;
                }
            }
        }
        for (size_t windingIndex = 0; windingIndex < numberGroups; ++windingIndex) {
            if (!entry.anchorPerWinding[windingIndex]) {
                continue;
            }
            double anchorCurrent = value_at(referenceHarmonicPerWinding[windingIndex], entry.anchorPerWinding[windingIndex].value());
            for (auto& fieldPerWinding : entry.unitFieldPerInducedPointPerWinding) {
                fieldPerWinding[windingIndex].first /= anchorCurrent;
                fieldPerWinding[windingIndex].second /= anchorCurrent;
            }
            for (auto& screenedSums : entry.screenedPerInducedPoint) {
                for (auto& sum : screenedSums) {
                    if (sum.windingIndex == windingIndex) {
                        sum.fieldX /= anchorCurrent;
                        sum.fieldY /= anchorCurrent;
                    }
                }
            }
        }

        TurnFieldSums sums{entry.unitFieldPerInducedPointPerWinding, scales_for(entry.anchorPerWinding), entry.screenedPerInducedPoint};
        if (cacheLimit > 0) {
            entry.key = std::move(key);
            entry.bytes = turn_sums_entry_bytes(entry);
            std::lock_guard<std::mutex> lock(cache.mutex);
            // A mesh larger than the whole budget is not kept, rather than emptying the cache for it.
            if (entry.bytes <= cacheLimit) {
                cache.bytes += entry.bytes;
                cache.entries.push_front(std::move(entry));
                while (cache.bytes > cacheLimit) {
                    cache.bytes -= cache.entries.back().bytes;
                    cache.entries.pop_back();
                }
            }
        }
        return sums;
    };

    if (windowBoundaryModel) {
        _fringingEffectModel->setup_window_boundary(magnetic, operatingPoint);
    }
    // ABT #2758: the wall sources per unit net ampere-turn (they sum to -1), imaged in the conductors' lattice, and
    // their field split into the exact near sheets and the interpolated far images (MagneticField::WindowWallField).
    std::vector<WindowWallSheet> netMmfWallSheets;
    std::shared_ptr<const WindowWallField> netMmfWallField;
    if (netMmfOnWalls) {
        netMmfWallSheets = CoilMesher::generate_window_wall_sheets(magnetic, operatingPoint);
        auto sameSheet = [](const WindowWallSheet& a, const WindowWallSheet& b) {
            return a.start == b.start && a.end == b.end && a.current == b.current && a.winding == b.winding && a.window == b.window;
        };
        auto build = [&]() {
            auto windingWindow = core.get_processed_description().value().get_winding_windows()[0];
            if (!windingWindow.get_width() || !windingWindow.get_height()) {
                throw InvalidInputException(ErrorCode::MISSING_DATA, "Window wall field: the winding window has no width/height");
            }
            const double windowX0 = core.get_columns()[core.get_main_column_index()].get_width() / 2;
            const double windowY0 = -windingWindow.get_height().value() / 2;
            return build_window_wall_field(netMmfWallSheets, windowX0, windowX0 + windingWindow.get_width().value(), windowY0, windowY0 + windingWindow.get_height().value(),
                                           inducedFields[0].get_data().size());
        };
        if (_windowWallFieldCache) {
            std::lock_guard<std::mutex> lock(_windowWallFieldCache->mutex);
            auto& cached = _windowWallFieldCache->field;
            if (!cached || cached->sheets.size() != netMmfWallSheets.size() ||
                !std::equal(cached->sheets.begin(), cached->sheets.end(), netMmfWallSheets.begin(), sameSheet)) {
                cached = build();
                _windowWallFieldCache->fieldPerPoint.clear();
            }
            netMmfWallField = cached;
        }
        else {
            netMmfWallField = build();
        }
    }
    // The unscreened unit wall field at a point: from the shared cache when one was handed in, else evaluated here.
    auto netMmfWallFieldAt = [&](double pointX, double pointY) {
        if (_windowWallFieldCache) {
            std::lock_guard<std::mutex> lock(_windowWallFieldCache->mutex);
            auto cached = _windowWallFieldCache->fieldPerPoint.find({pointX, pointY});
            if (cached != _windowWallFieldCache->fieldPerPoint.end()) {
                return cached->second;
            }
        }
        auto unitField = evaluate_window_wall_field(*netMmfWallField, pointX, pointY);
        if (_windowWallFieldCache) {
            std::lock_guard<std::mutex> lock(_windowWallFieldCache->mutex);
            _windowWallFieldCache->fieldPerPoint[{pointX, pointY}] = unitField;
        }
        return unitField;
    };
    std::shared_ptr<const FlatCellFieldOperator> flatCellOperator;
    if (flatCellSources) {
        if (inducedFields.empty()) {
            throw HarmonicSelectionMismatchException("Magnetic field: the flat turns' width cells have no induced harmonic to be evaluated at");
        }
        const auto& inducedData = inducedFields[0].get_data();
        std::vector<bool> skipPoint(inducedData.size(), false);
        for (size_t pointIndex = 0; pointIndex < inducedData.size(); ++pointIndex) {
            skipPoint[pointIndex] = !inducedData[pointIndex].get_turn_index() && is_inside_core(inducedData[pointIndex], coreColumnWidth, coreWidth, coreShapeFamily);
        }
        flatCellOperator = build_flat_cell_field_operator(parallelCurrentSplit.value(), turns, _wirePerWinding, windingIndexPerTurn, core, inducedData, skipPoint,
                                                          axisymmetricWindow);
    }
    // ABT #1645: per induced point, the wall field split by the foil strips it crosses (filled on first use).
    std::vector<std::optional<std::pair<std::pair<double, double>, std::vector<ScreenedFieldSum>>>> wallScreeningPerInducedPoint;
    // The unscreened wall field per unit net ampere-turns at each induced point: geometry only, and the induced points
    // are the same at every harmonic (build_turn_field_sums checks it), so it is evaluated once per point, on first use.
    std::vector<std::optional<std::pair<double, double>>> wallFieldPerInducedPoint;
    // ABT #2384: per induced point, each gap-slot correction piece's field per unit current (the geometry is the same at every harmonic).
    std::vector<std::optional<SlotCorrection::PointBasis>> slotPieceFieldPerInducedPoint;
    std::vector<std::optional<std::vector<std::pair<double, double>>>> wallFieldPerWindingPerInducedPoint;
    std::vector<std::vector<ScreenedFieldSum>> wallScreeningPerWindingPerInducedPoint;

    for (size_t harmonicIndex = 0; harmonicIndex < inducingValues.size(); ++harmonicIndex){
        std::vector<ComplexFieldPoint> fieldPoints;
        std::vector<ComplexFieldPoint> quadratureFieldPoints;

        if (inducedFields[harmonicIndex].get_data().size() == 0) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Empty complexField");
        }

        // Every kernel is LINEAR in the inducing current, so a turn of winding k with complex
        // current value * exp(j phase_k) contributes (Hx, Hy) * cos(phase_k) in phase and
        // (Hx, Hy) * sin(phase_k) in quadrature, from ONE kernel evaluation. The gauge winding
        // has phase exactly 0 (cos 1, sin 0), so a single winding or windings in exact antiphase
        // reproduce the amplitude-only in-phase field bit for bit.
        const auto& currentPhasePerWinding = currentPhasePerHarmonicPerWinding[harmonicIndex];
        std::vector<double> inPhaseFactorPerWinding(currentPhasePerWinding.size());
        std::vector<double> quadratureFactorPerWinding(currentPhasePerWinding.size());
        bool anyQuadratureCurrent = false;
        for (size_t windingIndex = 0; windingIndex < currentPhasePerWinding.size(); ++windingIndex) {
            inPhaseFactorPerWinding[windingIndex] = std::cos(currentPhasePerWinding[windingIndex]);
            quadratureFactorPerWinding[windingIndex] = std::sin(currentPhasePerWinding[windingIndex]);
            if (quadratureFactorPerWinding[windingIndex] != 0) {
                anyQuadratureCurrent = true;
            }
        }
        // ABT #1314: with a parallel split every strand carries its own complex current: a turn's inducing points carry
        // value * factor, value the mesher's (amplitude x DC divider x direction x image weight). Empty without a split.
        std::vector<std::complex<double>> factorPerTurn;
        std::vector<std::complex<double>> factorPerGroup;
        if (parallelCurrentSplit) {
            const size_t splitIndex = parallelCurrentSplit->frequency_index(inducingFrequencies[harmonicIndex]);
            const auto& splitCurrentPerTurn = parallelCurrentSplit->currentPerTurnPerFrequency[splitIndex];
            factorPerTurn.assign(turns.size(), 0.0);
            factorPerGroup.assign(numberCurrentGroups, 0.0);
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                size_t windingIndex = windingIndexPerTurn[turnIndex];
                std::complex<double> factor;
                if (magnetic.get_mutable_coil().get_number_parallels(windingIndex) == 1) {
                    factor = std::complex<double>(inPhaseFactorPerWinding[windingIndex], quadratureFactorPerWinding[windingIndex]);
                }
                else {
                    // The mesher scaled this turn's points by the winding's amplitude at this harmonic (1 A for a winding
                    // of parallels that carries nothing here: its parallels can still circulate a current between them).
                    double amplitude = meshAmplitudePerHarmonicPerWinding.at(harmonicIndex).at(windingIndex);
                    if (amplitude == 0) {
                        if (std::abs(splitCurrentPerTurn[turnIndex]) > 0) {
                            throw NotImplementedException("Parallel current split: the parallels of winding " + std::to_string(windingIndex) +
                                                          " carry a circulating current at " + std::to_string(inducingFrequencies[harmonicIndex]) +
                                                          " Hz where the winding carries none; the inducing mesh has no current to scale");
                        }
                    }
                    else {
                        if (!(dcDividerPerTurn[turnIndex] > 0)) {
                            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Parallel current split: turn " + std::to_string(turnIndex) +
                                                       " has no DC current share to rescale");
                        }
                        factor = splitCurrentPerTurn[turnIndex] / (amplitude * dcDividerPerTurn[turnIndex]);
                    }
                }
                factorPerTurn[turnIndex] = factor;
                factorPerGroup[groupPerTurn[turnIndex]] = factor;
                if (factor.imag() != 0) {
                    anyQuadratureCurrent = true;
                }
            }
        }

        // The gap fringing field of THIS harmonic (ABT #1463): every harmonic of the magnetizing
        // flux drives its own gap field, on its own phase. The gap carries the core's magnetizing
        // MMF, which by Ampere around the core path is sum_k N_k i_k = R_core * Phi: the load
        // currents cancel there by definition. So the magnetizing MMF the winding currents "already
        // carry" IS their net MMF M_w, and "M_w + N_p I_mag - (the part of M_w that is magnetizing)"
        // is exactly N_p I_mag = R_core Phi: no threshold, no decomposition of the currents. The
        // flux itself comes from the source that is exact for the input:
        //  - one winding: its current is the magnetizing current (nothing can cancel it), so
        //    M_h = c N I_h (MAS amplitude, Fourier phase against the gauge -- phase 0 when it is the
        //    gauge) and H_gap,h = M_h / (R_core(f_h) A_e mu_0);
        //  - several windings: Faraday on winding 0, v_0 = N_0 dPhi/dt (dot convention; Phi counts
        //    positive for current into the dot, which is the turn-field frame: filament current =
        //    direction x MAS current = into-dot current). With x(t) = Re(X e^{j w t}),
        //    B_h = V_0,h / (j w_h N_0 A_e) and H_gap,h = B_h / mu_0. For a flyback the windings'
        //    currents carry the magnetizing MMF and Faraday reproduces their net MMF; for a
        //    transformer given ideal (exactly cancelling) currents Faraday still gives the
        //    magnetizing field, which the net MMF (zero) would lose. MKF's derived
        //    magnetizingCurrent is NOT used: for FLYBACK_PRIMARY/UNIPOLAR_TRIANGULAR labels it is a
        //    triangle rebuilt from the current's duty cycle that ignores a DCM dead time (h1 on a
        //    DCM flyback: 17% low and 29 degrees off the windings' net MMF).
        // The DC bin drives no eddy loss and gets no gap field (as before).
        // IMAGED_MMF_SHEETS (below) still sizes and phases its gap sheets from the derived
        // magnetizingCurrent, and so shares that DCM defect; left as is.
        struct GapSource {
            double magnitude;
            double inPhaseFactor;
            double quadratureFactor;
        };
        std::optional<GapSource> gapSource;
        auto get_gap_source = [&]() -> GapSource {
            if (gapSource) {
                return gapSource.value();
            }
            double harmonicFrequency = inducingFrequencies[harmonicIndex];
            if (!(harmonicFrequency > 0)) {
                gapSource = GapSource{0, 0, 0};
                return gapSource.value();
            }
            if (!gaugePhasePerHarmonic[harmonicIndex]) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Gap field at " + std::to_string(harmonicFrequency) +
                                           " Hz: no winding current carries this harmonic, so there is no phase reference");
            }
            const auto& functionalDescription = magnetic.get_coil().get_functional_description();
            const auto& excitations = operatingPoint.get_excitations_per_winding();
            if (excitations.empty() || functionalDescription.empty()) {
                throw InvalidInputException(ErrorCode::MISSING_DATA, "Gap field: no windings or no excitations");
            }
            std::complex<double> fieldPhasor;
            if (functionalDescription.size() == 1) {
                auto current = excitations[0].get_current();
                if (!current || !current->get_harmonics()) {
                    throw InvalidInputException(ErrorCode::MISSING_DATA, "Gap field at " + std::to_string(harmonicFrequency) + " Hz: the winding has no current harmonics");
                }
                const auto harmonics = current->get_harmonics().value();
                double amplitude = 0;
                bool found = false;
                for (size_t index = 0; index < harmonics.get_frequencies().size(); ++index) {
                    if (harmonics.get_frequencies()[index] == harmonicFrequency) {
                        amplitude = harmonics.get_amplitudes()[index];
                        found = true;
                        break;
                    }
                }
                if (!found) {
                    throw CalculationException(ErrorCode::CALCULATION_ERROR, "Gap field at " + std::to_string(harmonicFrequency) +
                                               " Hz: the winding current's harmonics do not list the inducing harmonic");
                }
                if (amplitude == 0) {
                    gapSource = GapSource{0, 0, 0};
                    return gapSource.value();
                }
                double numberTurns = static_cast<double>(functionalDescription[0].get_number_turns());
                double magnetomotiveForce = currentDirectionPerWinding.at(0) * numberTurns * amplitude;
                // The signed MMF is a factor: std::polar's magnitude must not be negative (libc++, the WASM engine's library,
                // returns NaN for it).
                fieldPhasor = magnetomotiveForce * get_magnetic_field_strength_gap_per_ampere_turn(magnetic, harmonicFrequency) *
                              std::polar(1.0, currentPhasePerHarmonicPerWinding[harmonicIndex].at(0));
            }
            else {
                auto voltage = excitations[0].get_voltage();
                if (!voltage || !voltage->get_waveform()) {
                    throw InvalidInputException(ErrorCode::MISSING_DATA, "Gap field at " + std::to_string(harmonicFrequency) +
                                                " Hz: with several windings the magnetizing flux comes from winding 0's voltage (Faraday), and it has no voltage waveform");
                }
                double effectiveArea = magnetic.get_core().get_processed_description()->get_effective_parameters().get_effective_area();
                double numberTurns = static_cast<double>(functionalDescription[0].get_number_turns());
                if (!(effectiveArea > 0) || !(numberTurns > 0)) {
                    throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Gap field: effective area " + std::to_string(effectiveArea) +
                                               " m2 and winding 0 turns " + std::to_string(numberTurns) + " must both be positive");
                }
                auto voltagePhasor = CoilMesher::calculate_harmonic_phasor(voltage->get_waveform().value(), excitations[0].get_frequency(), harmonicFrequency);
                double angularFrequency = 2 * std::numbers::pi * harmonicFrequency;
                auto fluxDensityPhasor = voltagePhasor / (std::complex<double>(0, 1) * angularFrequency * numberTurns * effectiveArea);
                fieldPhasor = fluxDensityPhasor / Constants().vacuumPermeability * std::polar(1.0, -gaugePhasePerHarmonic[harmonicIndex].value());
            }
            double magnitude = std::abs(fieldPhasor);
            if (!(magnitude > 0)) {
                gapSource = GapSource{0, 0, 0};
                return gapSource.value();
            }
            gapSource = GapSource{magnitude, fieldPhasor.real() / magnitude, fieldPhasor.imag() / magnitude};
            return gapSource.value();
        };

        // The rod's end-face charge at this harmonic: Q = Phi / mu_0, Phi = L / N0^2 x the net ampere-turns, each winding's
        // turns x its current x its direction, at its phase (the turns' frame: cos in phase, sin in quadrature).
        std::optional<std::complex<double>> rodEndCharge;
        auto get_rod_end_charge = [&]() -> std::complex<double> {
            if (rodEndCharge) {
                return rodEndCharge.value();
            }
            std::complex<double> ampereTurns = 0;
            const auto& functionalDescription = magnetic.get_coil().get_functional_description();
            for (size_t windingIndex = 0; windingIndex < functionalDescription.size(); ++windingIndex) {
                const double amplitude = currentAmplitudePerHarmonicPerWinding.at(harmonicIndex).at(windingIndex);
                if (amplitude == 0) {
                    continue;
                }
                // The direction (+-1) is a factor: std::polar's magnitude must not be negative (libc++ returns NaN for it).
                ampereTurns += currentDirectionPerWinding.at(windingIndex) * static_cast<double>(functionalDescription[windingIndex].get_number_turns()) * amplitude *
                               std::polar(1.0, currentPhasePerHarmonicPerWinding.at(harmonicIndex).at(windingIndex));
            }
            rodEndCharge = rodFluxPerAmpereTurnOverTurns * ampereTurns / Constants().vacuumPermeability;
            return rodEndCharge.value();
        };

        // IMAGED_MMF_SHEETS: the whole window field (turns and gap sheets) at every induced point,
        // width samples included -- the sheets only balance the turns when both are present.
        if (_magneticFieldStrengthModel == MagneticFieldStrengthModels::IMAGED_MMF_SHEETS) {
            auto imagedModel = std::dynamic_pointer_cast<MagneticFieldStrengthImagedMmfSheetsModel>(_model);
            double harmonicFrequency = inducingFrequencies[harmonicIndex];
            size_t numberWindings = magnetic.get_coil().get_functional_description().size();
            // Each winding's current at this harmonic, as the CoilMesher reads it (a winding
            // without this harmonic, or with it zero in its list and its waveform, carries none of it, ABT #1880).
            std::vector<double> inPhaseCurrentPerWinding(numberWindings, 0.0);
            std::vector<double> quadratureCurrentPerWinding(numberWindings, 0.0);
            // ABT #1314: with a parallel split, the amplitudes, and each turn's complex share in phase and in quadrature.
            std::vector<double> amplitudePerWinding(numberWindings, 0.0);
            std::vector<double> inPhaseMultiplierPerTurn;
            std::vector<double> quadratureMultiplierPerTurn;
            for (const auto& factor : factorPerTurn) {
                inPhaseMultiplierPerTurn.push_back(factor.real());
                quadratureMultiplierPerTurn.push_back(factor.imag());
            }
            for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                if (currentAmplitudePerHarmonicPerWinding.at(harmonicIndex).at(windingIndex) == 0) {
                    continue;  // its phase entry is a placeholder: it carries nothing at this harmonic (ABT #1880)
                }
                auto current = operatingPoint.get_excitations_per_winding()[windingIndex].get_current();
                if (!current || !current->get_harmonics()) {
                    throw InvalidInputException(ErrorCode::MISSING_DATA, "IMAGED_MMF_SHEETS: winding " + std::to_string(windingIndex) + " has no current harmonics");
                }
                auto harmonics = current->get_harmonics().value();
                for (size_t k = 0; k < harmonics.get_frequencies().size(); ++k) {
                    if (std::abs(harmonics.get_frequencies()[k] - harmonicFrequency) <= 1e-9 * harmonicFrequency) {
                        amplitudePerWinding[windingIndex] = harmonics.get_amplitudes()[k];
                        inPhaseCurrentPerWinding[windingIndex] = harmonics.get_amplitudes()[k] * inPhaseFactorPerWinding[windingIndex];
                        quadratureCurrentPerWinding[windingIndex] = harmonics.get_amplitudes()[k] * quadratureFactorPerWinding[windingIndex];
                        break;
                    }
                }
            }
            // The gap sheets carry the magnetizing current of this harmonic, on its phase.
            double gapInPhaseCurrent = 0;
            double gapQuadratureCurrent = 0;
            if (includeFringing && !imagedModel->get_gap_sources().empty()) {
                if (!mas_access::magnetizing_current_ref(operatingPoint.get_excitations_per_winding()[0])) {
                    auto magnetizingInductance = MagneticSimulator().calculate_magnetizing_inductance(operatingPoint, magnetic);
                    auto magnetizingCurrent = Inputs::calculate_magnetizing_current(operatingPoint, 0,
                                                                                   resolve_dimensional_values(magnetizingInductance.get_magnetizing_inductance()),
                                                                                   magnetic.get_turns_ratios(), true, std::nullopt, nullptr,
                                                                                   magnetic.get_coil().get_isolation_sides());
                    operatingPoint.get_mutable_excitations_per_winding()[0].set_magnetizing_current(magnetizingCurrent);
                }
                auto magnetizingCurrentSignal = operatingPoint.get_excitations_per_winding()[0].get_magnetizing_current().value();
                if (!mas_access::waveform_ref(magnetizingCurrentSignal)) {
                    throw InvalidInputException(ErrorCode::MISSING_DATA, "IMAGED_MMF_SHEETS: the magnetizing current has no waveform");
                }
                auto magnetizingWaveform = magnetizingCurrentSignal.get_waveform().value();
                auto phasor = CoilMesher::calculate_harmonic_phasor(magnetizingWaveform, operatingPoint.get_excitations_per_winding()[0].get_frequency(), harmonicFrequency);
                double waveformScale = 0;
                for (auto value : magnetizingWaveform.get_data()) {
                    waveformScale = std::max(waveformScale, std::abs(value));
                }
                if (std::abs(phasor) > 1e-9 * waveformScale) {
                    if (!gaugePhasePerHarmonic[harmonicIndex]) {
                        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "IMAGED_MMF_SHEETS at " + std::to_string(harmonicFrequency) +
                                                   " Hz: no winding current carries this harmonic, so there is no phase reference");
                    }
                    double magnetizingPhase = std::arg(phasor) - gaugePhasePerHarmonic[harmonicIndex].value();
                    gapInPhaseCurrent = std::abs(phasor) * std::cos(magnetizingPhase);
                    gapQuadratureCurrent = std::abs(phasor) * std::sin(magnetizingPhase);
                }
            }
            for (const auto& inducedFieldPoint : inducedFields[harmonicIndex].get_data()) {
                double x = inducedFieldPoint.get_point()[0];
                double y = inducedFieldPoint.get_point()[1];
                auto excludedTurn = inducedFieldPoint.get_turn_index();
                auto [turnsX, turnsY] = factorPerTurn.empty() ? imagedModel->turns_field(x, y, inPhaseCurrentPerWinding, excludedTurn) :
                                                                imagedModel->turns_field(x, y, amplitudePerWinding, excludedTurn, &inPhaseMultiplierPerTurn);
                double quadratureX = 0, quadratureY = 0;
                if (anyQuadratureCurrent) {
                    std::tie(quadratureX, quadratureY) = factorPerTurn.empty() ? imagedModel->turns_field(x, y, quadratureCurrentPerWinding, excludedTurn) :
                        imagedModel->turns_field(x, y, amplitudePerWinding, excludedTurn, &quadratureMultiplierPerTurn);
                }
                double totalX = turnsX, totalY = turnsY;
                if (gapInPhaseCurrent != 0 || gapQuadratureCurrent != 0) {
                    auto [gapsX, gapsY] = imagedModel->gaps_field(x, y);
                    totalX += gapsX * gapInPhaseCurrent;
                    totalY += gapsY * gapInPhaseCurrent;
                    quadratureX += gapsX * gapQuadratureCurrent;
                    quadratureY += gapsY * gapQuadratureCurrent;
                }
                if (std::isnan(totalX) || std::isnan(totalY) || std::isnan(quadratureX) || std::isnan(quadratureY)) {
                    throw NaNResultException("NaN found in IMAGED_MMF_SHEETS magnetic field calculation");
                }
                ComplexFieldPoint complexFieldPoint;
                complexFieldPoint.set_point(inducedFieldPoint.get_point());
                complexFieldPoint.set_real(totalX);
                complexFieldPoint.set_imaginary(totalY);
                if (excludedTurn) {
                    complexFieldPoint.set_turn_index(excludedTurn.value());
                }
                if (inducedFieldPoint.get_label()) {
                    complexFieldPoint.set_label(inducedFieldPoint.get_label().value());
                }
                fieldPoints.push_back(complexFieldPoint);
                ComplexFieldPoint quadratureFieldPoint(complexFieldPoint);
                quadratureFieldPoint.set_real(quadratureX);
                quadratureFieldPoint.set_imaginary(quadratureY);
                quadratureFieldPoints.push_back(quadratureFieldPoint);
            }
            complexFieldPerHarmonic[harmonicIndex].set_data(fieldPoints);
            quadratureComplexFieldPerHarmonic[harmonicIndex].set_data(quadratureFieldPoints);
            continue;
        }

        // For ALBACH model, use a more efficient approach that calculates
        // the total field from all turns at once for each induced point.
        if (_magneticFieldStrengthModel == MagneticFieldStrengthModels::ALBACH) {
            auto albach2DModel = std::dynamic_pointer_cast<MagneticFieldStrengthAlbach2DModel>(_model);
            if (albach2DModel) {
                // Update turn currents based on harmonic data
                const auto& harmonicValues = inducingValues[harmonicIndex];
                std::vector<double> turnCurrents(turns.size(), 0.0);
                std::vector<double> quadratureTurnCurrents(turns.size(), 0.0);
                
                // Collect fringing field inducing points (those without turn_index)
                std::vector<FieldPoint> fringingPoints;
                
                for (size_t pointIndex = 0; pointIndex < inducingPoints.size(); ++pointIndex) {
                    const auto& inducingPoint = inducingPoints[pointIndex];
                    const double inducingValue = harmonicValues[pointIndex];
                    if (inducingPoint.get_turn_index()) {
                        size_t turnIdx = inducingPoint.get_turn_index().value();
                        if (turnIdx < turnCurrents.size()) {
                            size_t turnWindingIndex = windingIndexPerTurn[turnIdx];
                            if (!factorPerTurn.empty()) {
                                turnCurrents[turnIdx] = inducingValue * factorPerTurn[turnIdx].real();
                                quadratureTurnCurrents[turnIdx] = inducingValue * factorPerTurn[turnIdx].imag();
                            }
                            else {
                                turnCurrents[turnIdx] = inducingValue * inPhaseFactorPerWinding[turnWindingIndex];
                                quadratureTurnCurrents[turnIdx] = inducingValue * quadratureFactorPerWinding[turnWindingIndex];
                            }
                        }
                    } else {
                        // This is a fringing field equivalent point (from ALBACH fringing model)
                        fringingPoints.push_back(inducingPoint);
                        fringingPoints.back().set_value(inducingValue);
                    }
                }
                albach2DModel->updateTurnCurrents(turnCurrents);

                // Update skin depths for frequency-dependent current distribution (Wang 2018)
                // At high frequency, current concentrates at conductor edges
                double frequency = inducingFrequencies[harmonicIndex];
                if (frequency > 0 && !_wirePerWinding.empty()) {
                    // Use the first wire to calculate a representative skin depth
                    // In practice, all wires in a winding should have similar material
                    double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(
                        _wirePerWinding[0], frequency, operatingPoint.get_conditions().get_ambient_temperature());
                    albach2DModel->updateSkinDepths(skinDepth);
                }
                
                // Create a model for computing fringing field contribution from equivalent current loops (ALBACH model)
                // Using BINNS_LAWRENSON to compute the field from the equivalent current loops
                auto fringingFieldModel = factory(MagneticFieldStrengthModels::BINNS_LAWRENSON);
                
                // For ROSHEN and SULLIVAN fringing, we need the gap field strength
                // (both use direct gap-to-point calculation via get_magnetic_field_strength_between_gap_and_point).
                // Also needed when ALBACH fringing routed out-of-validity gaps to Roshen.
                double magneticFieldStrengthGap = 0;
                if ((_magneticFieldStrengthFringingEffectModel == MagneticFieldStrengthFringingEffectModels::ROSHEN ||
                     _magneticFieldStrengthFringingEffectModel == MagneticFieldStrengthFringingEffectModels::SULLIVAN ||
                     !albachOutOfRangeGaps.empty()) && includeFringing && hasFunctionalGap) {
                    magneticFieldStrengthGap = get_gap_source().magnitude;
                }
                
                // Calculate field at each induced point directly from all turns
                // Quadrature part of the fringing field per emitted point (the in-phase part is
                // added in place), replayed by the quadrature sweep below.
                std::vector<std::pair<double, double>> fringingQuadraturePerPoint;
                for (auto& inducedFieldPoint : inducedFields[harmonicIndex].get_data()) {
                    // Skip points inside the core
                    if (is_inside_core(inducedFieldPoint, coreColumnWidth, coreWidth, coreShapeFamily)) {
                        continue;
                    }

                    // Width samples feed the Wang perpendicular-field integral, whose
                    // FEM validation covers ONLY the gap-fringing field. Turn fields at
                    // these points are filament-discretization artifacts: a neighbouring
                    // foil/planar sheet reduced to filaments reads kA/m of perpendicular
                    // field where the real co-extensive sheet produces ~none (ABT #182,
                    // 208 W on a 4-turn foil whose Dowell loss is ~2 W), and the induced
                    // turn's own filaments add subdivision noise on top. Inter-conductor
                    // proximity stays with the lumped labeled points.
                    bool fringingOnlyPoint = inducedFieldPoint.get_label() &&
                                             inducedFieldPoint.get_label().value() == "widthsample";
                    ComplexFieldPoint complexFieldPoint;
                    if (fringingOnlyPoint) {
                        complexFieldPoint.set_real(0);
                        complexFieldPoint.set_imaginary(0);
                        complexFieldPoint.set_point(inducedFieldPoint.get_point());
                        if (inducedFieldPoint.get_turn_index()) {
                            complexFieldPoint.set_turn_index(inducedFieldPoint.get_turn_index().value());
                        }
                        complexFieldPoint.set_label(inducedFieldPoint.get_label().value());
                    }
                    else {
                        complexFieldPoint = albach2DModel->calculateTotalFieldAtPoint(inducedFieldPoint);
                    }
                    
                    // Add fringing field contribution based on configured fringing model. The
                    // fringing field carries the magnetizing flux's phase (see
                    // get_gap_source): cos in phase, sin in quadrature.
                    double fringingQuadratureX = 0;
                    double fringingQuadratureY = 0;
                    auto add_fringing = [&](const ComplexFieldPoint& contribution) {
                        double inPhaseFactor = get_gap_source().inPhaseFactor;
                        double quadratureFactor = get_gap_source().quadratureFactor;
                        complexFieldPoint.set_real(complexFieldPoint.get_real() + contribution.get_real() * inPhaseFactor);
                        complexFieldPoint.set_imaginary(complexFieldPoint.get_imaginary() + contribution.get_imaginary() * inPhaseFactor);
                        fringingQuadratureX += contribution.get_real() * quadratureFactor;
                        fringingQuadratureY += contribution.get_imaginary() * quadratureFactor;
                    };
                    if (includeFringing && hasFunctionalGap && get_gap_source().magnitude > 0) {
                        if (_magneticFieldStrengthFringingEffectModel == MagneticFieldStrengthFringingEffectModels::ALBACH) {
                            // ALBACH fringing: use equivalent current loops
                            for (auto& fringingPoint : fringingPoints) {
                                auto fringingContrib = fringingFieldModel->get_magnetic_field_strength_between_two_points(fringingPoint, inducedFieldPoint);
                                add_fringing(fringingContrib);
                            }
                            // Gaps beyond Albach's fitted validity: Roshen conformal model
                            for (auto& gap : albachOutOfRangeGaps) {
                                auto fringingContrib = albachFallbackRoshenModel.get_magnetic_field_strength_between_gap_and_point(gap, magneticFieldStrengthGap, inducedFieldPoint);
                                add_fringing(fringingContrib);
                            }
                        } else if (_magneticFieldStrengthFringingEffectModel == MagneticFieldStrengthFringingEffectModels::ROSHEN ||
                                   _magneticFieldStrengthFringingEffectModel == MagneticFieldStrengthFringingEffectModels::SULLIVAN) {
                            // ROSHEN and SULLIVAN fringing: compute field directly from each gap
                            for (auto& gap : gapping) {
                                if (gap.get_coordinates().value()[0] < 0) {
                                    continue;
                                }
                                // ABT #832: residual (mating-surface) gaps do not contribute
                                // fringing loss -- see the matching gate in the ALBACH branch.
                                if (gap.get_type() != GapType::SUBTRACTIVE && gap.get_type() != GapType::ADDITIVE) {
                                    continue;
                                }
                                auto fringingContrib = _fringingEffectModel->get_magnetic_field_strength_between_gap_and_point(gap, magneticFieldStrengthGap, inducedFieldPoint);
                                add_fringing(fringingContrib);
                            }
                        }
                    }
                    
                    if (std::isnan(complexFieldPoint.get_real()) || std::isnan(complexFieldPoint.get_imaginary())) {
                        throw NaNResultException("NaN found in ALBACH magnetic field calculation");
                    }
                    
                    fieldPoints.push_back(complexFieldPoint);
                    fringingQuadraturePerPoint.push_back({fringingQuadratureX, fringingQuadratureY});
                }

                // Quadrature sweep: the turns' quadrature currents plus the quadrature part of the
                // gap fringing field (the magnetizing current's phase) kept from the sweep above.
                if (anyQuadratureCurrent) {
                    albach2DModel->updateTurnCurrents(quadratureTurnCurrents);
                }
                size_t quadraturePointIndex = 0;
                for (auto& inducedFieldPoint : inducedFields[harmonicIndex].get_data()) {
                    if (is_inside_core(inducedFieldPoint, coreColumnWidth, coreWidth, coreShapeFamily)) {
                        continue;
                    }
                    bool fringingOnlyPoint = inducedFieldPoint.get_label() &&
                                             inducedFieldPoint.get_label().value() == "widthsample";
                    ComplexFieldPoint quadratureFieldPoint;
                    if (fringingOnlyPoint || !anyQuadratureCurrent) {
                        quadratureFieldPoint.set_real(0);
                        quadratureFieldPoint.set_imaginary(0);
                        quadratureFieldPoint.set_point(inducedFieldPoint.get_point());
                        if (inducedFieldPoint.get_turn_index()) {
                            quadratureFieldPoint.set_turn_index(inducedFieldPoint.get_turn_index().value());
                        }
                        if (inducedFieldPoint.get_label()) {
                            quadratureFieldPoint.set_label(inducedFieldPoint.get_label().value());
                        }
                    }
                    else {
                        quadratureFieldPoint = albach2DModel->calculateTotalFieldAtPoint(inducedFieldPoint);
                    }
                    quadratureFieldPoint.set_real(quadratureFieldPoint.get_real() + fringingQuadraturePerPoint[quadraturePointIndex].first);
                    quadratureFieldPoint.set_imaginary(quadratureFieldPoint.get_imaginary() + fringingQuadraturePerPoint[quadraturePointIndex].second);
                    ++quadraturePointIndex;
                    if (std::isnan(quadratureFieldPoint.get_real()) || std::isnan(quadratureFieldPoint.get_imaginary())) {
                        throw NaNResultException("NaN found in ALBACH quadrature magnetic field calculation");
                    }
                    quadratureFieldPoints.push_back(quadratureFieldPoint);
                }
                complexFieldPerHarmonic[harmonicIndex].set_data(fieldPoints);
                quadratureComplexFieldPerHarmonic[harmonicIndex].set_data(quadratureFieldPoints);
                continue; // Skip the standard per-turn-pair loop for this harmonic
            }
        }

        if (!turnFieldSums) {
            turnFieldSums = build_turn_field_sums();
        }
        const auto& scalePerWinding = turnFieldSums->scalePerHarmonicPerWinding[harmonicIndex];
        const auto& inducingValuesThisHarmonic = inducingValues[harmonicIndex];

        // ABT #1304: the net ampere-turns this harmonic drives round the window -- the conductors themselves, not
        // their images -- which the wall sources return, in phase and in quadrature with the gauge (each turn
        // carries its winding's phase).
        double netAmpereTurns = 0;
        double netQuadratureAmpereTurns = 0;
        if (windowBoundaryModel || netMmfOnWalls) {
            // The turn points that are not images, in mesh order (build_turn_field_sums listed them).
            for (size_t pointIndex : conductorPoints) {
                const double inducingValue = inducingValuesThisHarmonic[pointIndex];
                size_t inducingTurnIndex = static_cast<size_t>(inducingPoints[pointIndex].get_turn_index().value());
                size_t windingIndex = windingIndexPerTurn[inducingTurnIndex];
                if (!factorPerTurn.empty()) {
                    netAmpereTurns += inducingValue * factorPerTurn[inducingTurnIndex].real();
                    netQuadratureAmpereTurns += inducingValue * factorPerTurn[inducingTurnIndex].imag();
                    continue;
                }
                netAmpereTurns += inducingValue * inPhaseFactorPerWinding[windingIndex];
                netQuadratureAmpereTurns += inducingValue * quadratureFactorPerWinding[windingIndex];
            }
        }
        // Multi-window cores (ABT #2267): each winding's wall sheets, scaled so that in every window they return what
        // that winding's conductors (not their images) enclose there, in phase and in quadrature. The sheets per ampere
        // come from the reluctance network; the scale is measured on the mesh, so the conventions of both (turn
        // orientation, current direction) cannot disagree: every window must give the same scale, or this throws.
        std::vector<std::complex<double>> wallCurrentPerWinding;
        if (windowBoundaryModel && _fringingEffectModel->is_multi_window()) {
            const auto& returnedPerWindowPerWinding = _fringingEffectModel->get_returned_current_per_window_per_winding();
            const size_t numberWindows = returnedPerWindowPerWinding.size();
            const size_t numberWindings = magnetic.get_coil().get_functional_description().size();
            std::vector<std::vector<std::complex<double>>> enclosedPerWindowPerWinding(numberWindows, std::vector<std::complex<double>>(numberWindings, 0.0));
            for (size_t pointIndex : conductorPoints) {
                const auto& inducingFieldPoint = inducingPoints[pointIndex];
                const auto window = _fringingEffectModel->get_window_of_point(inducingFieldPoint.get_point()[0], inducingFieldPoint.get_point()[1]);
                if (!window) {
                    continue;  // a return conductor outside the core
                }
                size_t inducingTurnIndex = static_cast<size_t>(inducingFieldPoint.get_turn_index().value());
                size_t windingIndex = windingIndexPerTurn[inducingTurnIndex];
                const std::complex<double> factor = factorPerTurn.empty() ?
                    std::complex<double>(inPhaseFactorPerWinding[windingIndex], quadratureFactorPerWinding[windingIndex]) : factorPerTurn[inducingTurnIndex];
                enclosedPerWindowPerWinding[window.value()][windingIndex] += inducingValuesThisHarmonic[pointIndex] * factor;
            }
            wallCurrentPerWinding.assign(numberWindings, 0.0);
            for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                size_t reference = 0;
                double largestReturned = 0;
                double largestEnclosed = 0;
                for (size_t window = 0; window < numberWindows; ++window) {
                    largestEnclosed = std::max(largestEnclosed, std::abs(enclosedPerWindowPerWinding[window][windingIndex]));
                    if (std::abs(returnedPerWindowPerWinding[window][windingIndex]) > largestReturned) {
                        largestReturned = std::abs(returnedPerWindowPerWinding[window][windingIndex]);
                        reference = window;
                    }
                }
                if (!(largestReturned > 0)) {
                    if (largestEnclosed > 0) {
                        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "MMF_BOUNDARY on a multi-window core: winding " + std::to_string(windingIndex) +
                                                   " encloses current in a window but the reluctance network gives it no MMF");
                    }
                    continue;
                }
                const std::complex<double> scale = enclosedPerWindowPerWinding[reference][windingIndex] / returnedPerWindowPerWinding[reference][windingIndex];
                for (size_t window = 0; window < numberWindows; ++window) {
                    const std::complex<double> mismatch = enclosedPerWindowPerWinding[window][windingIndex] - scale * returnedPerWindowPerWinding[window][windingIndex];
                    // Against the winding's largest ampere-turns over every harmonic: a harmonic it carries no current at
                    // (1e-18 A of rounding) compares rounding with rounding.
                    double windingAmpereTurns = 0;
                    for (const auto& amplitudePerWinding : currentAmplitudePerHarmonicPerWinding) {
                        windingAmpereTurns = std::max(windingAmpereTurns, amplitudePerWinding.at(windingIndex));
                    }
                    windingAmpereTurns *= static_cast<double>(magnetic.get_coil().get_functional_description()[windingIndex].get_number_turns());
                    if (std::abs(mismatch) > 1e-6 * std::max(largestEnclosed, windingAmpereTurns)) {
                        std::ostringstream message;
                        message << std::setprecision(6) << "MMF_BOUNDARY on a multi-window core: winding " << windingIndex << " encloses "
                                << enclosedPerWindowPerWinding[window][windingIndex] << " A in window " << window << " where its wall sources return "
                                << scale * returnedPerWindowPerWinding[window][windingIndex] << " A (" << enclosedPerWindowPerWinding[reference][windingIndex]
                                << " A in window " << reference << ")";
                        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, message.str());
                    }
                }
                wallCurrentPerWinding[windingIndex] = scale;
            }
        }

        const auto& inducedDataThisHarmonic = inducedFields[harmonicIndex].get_data();
        const std::vector<std::complex<double>> transmissionPerStrip = strip_transmissions(inducingFrequencies[harmonicIndex]);
        // The resolved flat turns: each cell's current and each face sheet's D, as the split solved them, through the
        // operators at every induced point at once (the real part is the in-phase field, the imaginary the quadrature).
        std::vector<std::complex<double>> flatCellFieldX;
        std::vector<std::complex<double>> flatCellFieldY;
        if (flatCellOperator) {
            anyQuadratureCurrent = true;
            const size_t flatSplitIndex = parallelCurrentSplit->frequency_index(inducingFrequencies[harmonicIndex]);
            const size_t numberCells = flatCellOperator->flatIndexPerCell.size();
            std::vector<std::complex<double>> strengths(2 * numberCells);
            for (size_t cell = 0; cell < numberCells; ++cell) {
                const size_t flatIndex = flatCellOperator->flatIndexPerCell[cell];
                const size_t cellIndex = flatCellOperator->cellIndexPerCell[cell];
                strengths[cell] = parallelCurrentSplit->cellCurrentPerFrequency[flatSplitIndex][flatIndex][cellIndex];
                strengths[numberCells + cell] = parallelCurrentSplit->cellReactionPerFrequency[flatSplitIndex][flatIndex][cellIndex];
            }
            flatCellFieldX.assign(flatCellOperator->fieldX.rows(), 0.0);
            flatCellFieldY.assign(flatCellOperator->fieldY.rows(), 0.0);
            flatCellOperator->fieldX.multiply_add(strengths, flatCellFieldX);
            flatCellOperator->fieldY.multiply_add(strengths, flatCellFieldY);
        }
        // ABT #2384: the gap slots' reply to the cells, on the points the cells' field reaches.
        const std::vector<std::complex<double>>* slotPieceCurrentsFromCells = nullptr;
        if (flatCellOperator && slotCorrection) {
            const size_t flatSplitIndex = parallelCurrentSplit->frequency_index(inducingFrequencies[harmonicIndex]);
            if (parallelCurrentSplit->slotPieceCurrentFromCellsPerFrequency.size() != parallelCurrentSplit->frequencies.size() ||
                parallelCurrentSplit->slotPieceCurrentFromCellsPerFrequency[flatSplitIndex].size() != slotCorrection->number_pieces()) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: the parallel split carries no gap-slot currents for this window's mouths");
            }
            slotPieceCurrentsFromCells = &parallelCurrentSplit->slotPieceCurrentFromCellsPerFrequency[flatSplitIndex];
            if (slotPieceFieldPerInducedPoint.empty()) {
                slotPieceFieldPerInducedPoint.assign(inducedDataThisHarmonic.size(), {});
            }
        }
        // The inducing points that are not turns (equivalent fringing sources), in their original order: the
        // per-induced-point loop below sums only these, and scanning every turn point there to skip it was the
        // dominant cost of a leakage solve.
        // Each carries its value at this harmonic.
        std::vector<FieldPoint> nonTurnInducingPointsThisHarmonic;
        nonTurnInducingPointsThisHarmonic.reserve(nonTurnPoints.size());
        std::vector<const FieldPoint*> nonTurnInducingPoints;
        for (size_t pointIndex : nonTurnPoints) {
            nonTurnInducingPointsThisHarmonic.push_back(inducingPoints[pointIndex]);
            nonTurnInducingPointsThisHarmonic.back().set_value(inducingValuesThisHarmonic[pointIndex]);
            nonTurnInducingPoints.push_back(&nonTurnInducingPointsThisHarmonic.back());
        }
        fieldPoints.reserve(inducedDataThisHarmonic.size());
        quadratureFieldPoints.reserve(inducedDataThisHarmonic.size());
        for (size_t inducedIndex = 0; inducedIndex < inducedDataThisHarmonic.size(); ++inducedIndex) {
            const auto& inducedFieldPoint = inducedDataThisHarmonic[inducedIndex];
            double totalInducedFieldX = 0;
            double totalInducedFieldY = 0;
            double totalQuadratureInducedFieldX = 0;
            double totalQuadratureInducedFieldY = 0;

            // ROSHEN and SULLIVAN fringing are computed per-point in this loop (not via equivalent current loops)
            // Skip if using ALBACH H-field model since fringing is already added in the ALBACH branch above
            // ALBACH fringing model uses equivalent current loops which are added to the inducing mesh and processed below,
            // except for gaps beyond its fitted validity, which are routed through the Roshen model here.
            bool albachRoutedGapsPending = _magneticFieldStrengthFringingEffectModel == MagneticFieldStrengthFringingEffectModels::ALBACH &&
                                           !albachOutOfRangeGaps.empty();
            // On the neutral path the gaps are wall sources already; a fringing model on top would count them twice.
            if (!isAlbach && !windowBoundaryModel && (_magneticFieldStrengthFringingEffectModel == MagneticFieldStrengthFringingEffectModels::ROSHEN ||
                              _magneticFieldStrengthFringingEffectModel == MagneticFieldStrengthFringingEffectModels::SULLIVAN ||
                              albachRoutedGapsPending)) {
                // Every harmonic's gap field, from that harmonic's magnetizing flux (get_gap_source),
                // evaluated only when a functional gap exists to fringe.
                if (includeFringing && hasFunctionalGap && get_gap_source().magnitude > 0) {
                    double magneticFieldStrengthGap = get_gap_source().magnitude;

                    // Multi-column winding: the fringing conventions below are written
                    // for the x>0 window (gaps at x<0 are skipped, edge selection
                    // assumes the point sits right of the gap). Points in the mirrored
                    // (x<0) window see the mirror-symmetric field of the symmetric
                    // gap arrangement: evaluate at the mirrored point and flip the
                    // odd (x) component. Exact for symmetric gapping; asymmetric
                    // lateral gapping across sides is not represented yet.
                    auto fringingInducedPoint = inducedFieldPoint;
                    bool mirroredForFringing = false;
                    if (multiWindowCore && inducedFieldPoint.get_point()[0] < 0) {
                        auto mirroredPoint = inducedFieldPoint.get_point();
                        mirroredPoint[0] = -mirroredPoint[0];
                        fringingInducedPoint.set_point(mirroredPoint);
                        mirroredForFringing = true;
                    }

                    // For ALBACH fringing only the out-of-validity gaps are handled here
                    // (via Roshen); the in-range gaps went through equivalent current loops.
                    auto& gapsToProcess = albachRoutedGapsPending ? albachOutOfRangeGaps : gapping;
                    for (auto& gap : gapsToProcess) {
                        if (gap.get_coordinates().value()[0] < 0) {
                            continue;
                        }
                        // ABT #832: residual (mating-surface) gaps do not contribute
                        // fringing loss -- see the matching gate in the ALBACH branch.
                        if (gap.get_type() != GapType::SUBTRACTIVE && gap.get_type() != GapType::ADDITIVE) {
                            continue;
                        }
                        auto complexFieldPoint = albachRoutedGapsPending ?
                            albachFallbackRoshenModel.get_magnetic_field_strength_between_gap_and_point(gap, magneticFieldStrengthGap, fringingInducedPoint) :
                            _fringingEffectModel->get_magnetic_field_strength_between_gap_and_point(gap, magneticFieldStrengthGap, fringingInducedPoint);

                        // The magnetizing flux's phase: cos in phase, sin in quadrature.
                        double inPhaseFactor = get_gap_source().inPhaseFactor;
                        double quadratureFactor = get_gap_source().quadratureFactor;
                        double fringingX = mirroredForFringing ? -complexFieldPoint.get_real() : complexFieldPoint.get_real();
                        totalInducedFieldX += fringingX * inPhaseFactor;
                        totalInducedFieldY += complexFieldPoint.get_imaginary() * inPhaseFactor;
                        totalQuadratureInducedFieldX += fringingX * quadratureFactor;
                        totalQuadratureInducedFieldY += complexFieldPoint.get_imaginary() * quadratureFactor;
                        if (std::isnan(complexFieldPoint.get_real())) {
                            throw NaNResultException("NaN found in fringing field calculation");
                        }
                        if (std::isnan(complexFieldPoint.get_imaginary())) {
                            throw NaNResultException("NaN found in fringing field calculation");
                        }
                        // ABT #1645: Roshen's gap field leaves the gap mouth, the segment |y - y_gap| < g / 2 on the
                        // column face. Split the mouth like a wall sheet (where the line to the point passes a
                        // strip's end, or the mouth meets a strip's plane); a piece whose line crosses strips has
                        // its own Roshen field (the same formula over the piece) replaced by the transmitted one.
                        // Without crossing strips the whole-gap field above stands exactly as it was.
                        // SULLIVAN's gap field is a set of image filaments, not a mouth segment: not screened.
                        const bool roshenGapField = albachRoutedGapsPending || _magneticFieldStrengthFringingEffectModel == MagneticFieldStrengthFringingEffectModels::ROSHEN;
                        if (!screeningStrips.empty() && roshenGapField) {
                            const double gapX = gap.get_coordinates().value()[0];
                            const double gapY = gap.get_coordinates().value()[1];
                            const double mouthX = gapX == 0 ? gapX + gap.get_section_dimensions().value()[0] / 2 : gapX - gap.get_section_dimensions().value()[0] / 2;
                            const double mouthStartY = gapY - gap.get_length() / 2;
                            const double mouthLength = gap.get_length();
                            const double pointX = fringingInducedPoint.get_point()[0];
                            const double pointY = fringingInducedPoint.get_point()[1];
                            const auto inducedTurn = fringingInducedPoint.get_turn_index();
                            std::vector<double> breaks{0.0, 1.0};
                            auto add_break = [&breaks](double parameter) {
                                if (parameter > 0 && parameter < 1) {
                                    breaks.push_back(parameter);
                                }
                            };
                            for (const auto& strip : screeningStrips) {
                                if (inducedTurn && strip.turnIndex == inducedTurn.value()) {
                                    continue;
                                }
                                for (double side : {-0.5, 0.5}) {
                                    const double endX = strip.centreX + side * strip.width * strip.tangentX;
                                    const double endY = strip.centreY + side * strip.width * strip.tangentY;
                                    if (endX != pointX) {
                                        const double mouthCrossingY = pointY + (mouthX - pointX) / (endX - pointX) * (endY - pointY);
                                        add_break((mouthCrossingY - mouthStartY) / mouthLength);
                                    }
                                }
                                if (strip.normalY != 0) {
                                    add_break(-((mouthX - strip.centreX) * strip.normalX + (mouthStartY - strip.centreY) * strip.normalY) / (mouthLength * strip.normalY));
                                }
                            }
                            std::sort(breaks.begin(), breaks.end());
                            const std::complex<double> gapCurrent(inPhaseFactor, quadratureFactor);
                            for (size_t pieceIndex = 0; pieceIndex + 1 < breaks.size(); ++pieceIndex) {
                                const double from = mouthStartY + breaks[pieceIndex] * mouthLength;
                                const double to = mouthStartY + breaks[pieceIndex + 1] * mouthLength;
                                if (!(to > from)) {
                                    continue;
                                }
                                auto crossed = strips_between(screeningStrips, mouthX, 0.5 * (from + to), pointX, pointY, std::nullopt, inducedTurn);
                                if (crossed.empty()) {
                                    continue;
                                }
                                CoreGap piece = gap;
                                auto pieceCoordinates = gap.get_coordinates().value();
                                pieceCoordinates[1] = 0.5 * (from + to);
                                piece.set_coordinates(pieceCoordinates);
                                piece.set_length(to - from);
                                auto pieceField = albachRoutedGapsPending ?
                                    albachFallbackRoshenModel.get_magnetic_field_strength_between_gap_and_point(piece, magneticFieldStrengthGap, fringingInducedPoint) :
                                    _fringingEffectModel->get_magnetic_field_strength_between_gap_and_point(piece, magneticFieldStrengthGap, fringingInducedPoint);
                                ScreenedFieldSum screenedPiece{0, std::move(crossed), pieceField.get_real(), pieceField.get_imaginary()};
                                auto [transmittedX, transmittedY] = transmit_through_strips(screenedPiece, screeningStrips, transmissionPerStrip);
                                std::complex<double> changeX = gapCurrent * (transmittedX - screenedPiece.fieldX);
                                std::complex<double> changeY = gapCurrent * (transmittedY - screenedPiece.fieldY);
                                if (mirroredForFringing) {
                                    changeX = -changeX;
                                }
                                totalInducedFieldX += changeX.real();
                                totalInducedFieldY += changeY.real();
                                totalQuadratureInducedFieldX += changeX.imag();
                                totalQuadratureInducedFieldY += changeY.imag();
                            }
                        }
                    }
                }
            }

            // The rod's end-face flux (rod_end_field_per_charge), at every point, width samples included.
            if (rodGeometry) {
                const auto charge = get_rod_end_charge();
                if (std::abs(charge) > 0) {
                    auto [rodFieldX, rodFieldY] = rod_end_field_per_charge(rodGeometry.value(), inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1]);
                    totalInducedFieldX += rodFieldX * charge.real();
                    totalInducedFieldY += rodFieldY * charge.real();
                    totalQuadratureInducedFieldX += rodFieldX * charge.imag();
                    totalQuadratureInducedFieldY += rodFieldY * charge.imag();
                }
            }

            // Same fringing-only rule as the ALBACH branch above (ABT #182): width
            // samples must not receive turn fields — filament representations of
            // neighbouring flat conductors misread as kA/m of perpendicular field.
            // Fringing contributions (added into totalInducedFieldX/Y above, and the
            // Albach equivalent-current loops, which carry no turn_index) still apply.
            // The turns' field comes from turnFieldSums (above), which applies this rule,
            // the multi-column screening and the own-turn and inside-core exclusions.
            for (size_t windingIndex = 0; windingIndex < scalePerWinding.size(); ++windingIndex) {
                auto [windingFieldX, windingFieldY] = turnFieldSums->fieldPerInducedPointPerWinding[inducedIndex][windingIndex];
                // A turn of winding k carries value * exp(j phase_k): in phase and in quadrature.
                double scale = scalePerWinding[windingIndex];
                if (!factorPerGroup.empty()) {
                    // ABT #1314: per strand, its own complex current.
                    const std::complex<double> current = scale * factorPerGroup[windingIndex];
                    totalInducedFieldX += windingFieldX * current.real();
                    totalInducedFieldY += windingFieldY * current.real();
                    totalQuadratureInducedFieldX += windingFieldX * current.imag();
                    totalQuadratureInducedFieldY += windingFieldY * current.imag();
                    continue;
                }
                totalInducedFieldX += windingFieldX * scale * inPhaseFactorPerWinding[windingIndex];
                totalInducedFieldY += windingFieldY * scale * inPhaseFactorPerWinding[windingIndex];
                totalQuadratureInducedFieldX += windingFieldX * scale * quadratureFactorPerWinding[windingIndex];
                totalQuadratureInducedFieldY += windingFieldY * scale * quadratureFactorPerWinding[windingIndex];
            }
            if (flatCellOperator) {
                if (const auto row = flatCellOperator->rowPerInducedPoint.at(inducedIndex)) {
                    totalInducedFieldX += flatCellFieldX[row.value()].real();
                    totalInducedFieldY += flatCellFieldY[row.value()].real();
                    totalQuadratureInducedFieldX += flatCellFieldX[row.value()].imag();
                    totalQuadratureInducedFieldY += flatCellFieldY[row.value()].imag();
                    if (slotPieceCurrentsFromCells) {
                        auto& basis = slotPieceFieldPerInducedPoint[inducedIndex];
                        if (!basis) {
                            basis = slotCorrection->point_basis(inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1]);
                        }
                        std::vector<double> inPhaseCurrents(slotPieceCurrentsFromCells->size());
                        std::vector<double> quadratureCurrents(slotPieceCurrentsFromCells->size());
                        for (size_t piece = 0; piece < inPhaseCurrents.size(); ++piece) {
                            inPhaseCurrents[piece] = (*slotPieceCurrentsFromCells)[piece].real();
                            quadratureCurrents[piece] = (*slotPieceCurrentsFromCells)[piece].imag();
                        }
                        auto [inPhaseX, inPhaseY] = slotCorrection->combine(basis.value(), inPhaseCurrents);
                        auto [quadratureX, quadratureY] = slotCorrection->combine(basis.value(), quadratureCurrents);
                        totalInducedFieldX += inPhaseX;
                        totalInducedFieldY += inPhaseY;
                        totalQuadratureInducedFieldX += quadratureX;
                        totalQuadratureInducedFieldY += quadratureY;
                    }
                }
            }
            // ABT #1645: the turn fields that reach this point through foil strips, transmitted at this harmonic.
            for (const auto& screenedSum : turnFieldSums->screenedPerInducedPoint[inducedIndex]) {
                auto [transmittedX, transmittedY] = transmit_through_strips(screenedSum, screeningStrips, transmissionPerStrip);
                const std::complex<double> current = scalePerWinding[screenedSum.windingIndex] * (factorPerGroup.empty() ?
                    std::complex<double>(inPhaseFactorPerWinding[screenedSum.windingIndex], quadratureFactorPerWinding[screenedSum.windingIndex]) :
                    factorPerGroup[screenedSum.windingIndex]);
                totalInducedFieldX += (current * transmittedX).real();
                totalInducedFieldY += (current * transmittedY).real();
                totalQuadratureInducedFieldX += (current * transmittedX).imag();
                totalQuadratureInducedFieldY += (current * transmittedY).imag();
            }

            // Sources that are not turns -- equivalent fringing sources -- are summed per harmonic.
            for (const FieldPoint* inducingFieldPointPointer : nonTurnInducingPoints) {
                const auto& inducingFieldPoint = *inducingFieldPointPointer;
                // Multi-column winding: the main column magnetically screens the two
                // window sides from each other (the mirror-image walls).
                if (multiWindowCore &&
                    inducingFieldPoint.get_point()[0] * inducedFieldPoint.get_point()[0] < 0) {
                    continue;
                }

                auto [inducedFieldX, inducedFieldY] = _model->get_magnetic_field_strength_components_between_two_points(inducingFieldPoint, inducedFieldPoint, std::nullopt);

                // An equivalent fringing source: the magnetizing field, on the magnetizing
                // flux's phase.
                double inPhaseFactor = get_gap_source().inPhaseFactor;
                double quadratureFactor = get_gap_source().quadratureFactor;
                totalInducedFieldX += inducedFieldX * inPhaseFactor;
                totalInducedFieldY += inducedFieldY * inPhaseFactor;
                totalQuadratureInducedFieldX += inducedFieldX * quadratureFactor;
                totalQuadratureInducedFieldY += inducedFieldY * quadratureFactor;
                if (std::isnan(inducedFieldX)) {
                    throw NaNResultException("NaN found in magnetic field calculation");
                }
                if (std::isnan(inducedFieldY)) {
                    throw NaNResultException("NaN found in magnetic field calculation");
                }
            }
            if (!wallCurrentPerWinding.empty() && !is_inside_core(inducedFieldPoint, coreColumnWidth, coreWidth, coreShapeFamily)) {
                // Multi-window (ABT #2267): each winding's sheets in this point's window, at that winding's scale.
                if (wallFieldPerWindingPerInducedPoint.empty()) {
                    wallFieldPerWindingPerInducedPoint.resize(inducedDataThisHarmonic.size());
                }
                auto& wallFieldPerWinding = wallFieldPerWindingPerInducedPoint[inducedIndex];
                if (!wallFieldPerWinding) {
                    if (screeningStrips.empty()) {
                        wallFieldPerWinding = _fringingEffectModel->get_window_boundary_field_per_winding(inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1]);
                    }
                    else {
                        // ABT #1645 with each winding's sheets: the pieces whose field crosses foil strips, split once.
                        if (wallScreeningPerWindingPerInducedPoint.empty()) {
                            wallScreeningPerWindingPerInducedPoint.resize(inducedDataThisHarmonic.size());
                        }
                        std::vector<ScreenedFieldSum> screenedSums;
                        wallFieldPerWinding = _fringingEffectModel->get_window_boundary_field_screened_per_winding(
                            inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1], screeningStrips, inducedFieldPoint.get_turn_index(), screenedSums);
                        wallScreeningPerWindingPerInducedPoint[inducedIndex] = std::move(screenedSums);
                    }
                }
                if (!wallScreeningPerWindingPerInducedPoint.empty()) {
                    for (const auto& screenedSum : wallScreeningPerWindingPerInducedPoint[inducedIndex]) {
                        auto [transmittedX, transmittedY] = transmit_through_strips(screenedSum, screeningStrips, transmissionPerStrip);
                        const std::complex<double> current = wallCurrentPerWinding[screenedSum.windingIndex];
                        totalInducedFieldX += (current * transmittedX).real();
                        totalInducedFieldY += (current * transmittedY).real();
                        totalQuadratureInducedFieldX += (current * transmittedX).imag();
                        totalQuadratureInducedFieldY += (current * transmittedY).imag();
                    }
                }
                for (size_t windingIndex = 0; windingIndex < wallCurrentPerWinding.size(); ++windingIndex) {
                    const auto [unitX, unitY] = wallFieldPerWinding.value()[windingIndex];
                    if (std::isnan(unitX) || std::isnan(unitY)) {
                        throw NaNResultException("NaN found in the MMF_BOUNDARY window field");
                    }
                    totalInducedFieldX += unitX * wallCurrentPerWinding[windingIndex].real();
                    totalInducedFieldY += unitY * wallCurrentPerWinding[windingIndex].real();
                    totalQuadratureInducedFieldX += unitX * wallCurrentPerWinding[windingIndex].imag();
                    totalQuadratureInducedFieldY += unitY * wallCurrentPerWinding[windingIndex].imag();
                }
            }
            else if ((windowBoundaryModel || netMmfOnWalls) && (netAmpereTurns != 0 || netQuadratureAmpereTurns != 0) &&
                !is_inside_core(inducedFieldPoint, coreColumnWidth, coreWidth, coreShapeFamily)) {
                // The wall field is linear in the net ampere-turns: one unit evaluation, scaled per component.
                double boundaryFieldX;
                double boundaryFieldY;
                const std::vector<ScreenedFieldSum>* screenedWallSums = nullptr;
                if (screeningStrips.empty()) {
                    if (wallFieldPerInducedPoint.empty()) {
                        wallFieldPerInducedPoint.resize(inducedDataThisHarmonic.size());
                    }
                    auto& wallField = wallFieldPerInducedPoint[inducedIndex];
                    if (!wallField) {
                        if (netMmfOnWalls) {
                            // ABT #2758: the wall sources of a unit net ampere-turn, in the conductors' lattice.
                            wallField = netMmfWallFieldAt(inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1]);
                        }
                        else {
                            wallField = _fringingEffectModel->get_window_boundary_field(
                                inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1], 1.0);
                        }
                    }
                    std::tie(boundaryFieldX, boundaryFieldY) = wallField.value();
                }
                else {
                    // ABT #1645: the wall pieces whose field crosses foil strips, split once (the geometry does not
                    // change between harmonics) and transmitted per harmonic.
                    if (wallScreeningPerInducedPoint.empty()) {
                        wallScreeningPerInducedPoint.resize(inducedDataThisHarmonic.size());
                    }
                    auto& wallScreening = wallScreeningPerInducedPoint[inducedIndex];
                    if (!wallScreening) {
                        std::vector<ScreenedFieldSum> screenedSums;
                        std::pair<double, double> unscreened;
                        if (netMmfOnWalls) {
                            // ABT #2758: as the single-window MMF_BOUNDARY walls are screened: every sheet whole first,
                            // then each sheet with strips in the way taken out and put back piece by piece.
                            const double pointX = inducedFieldPoint.get_point()[0];
                            const double pointY = inducedFieldPoint.get_point()[1];
                            auto [unitX, unitY] = netMmfWallFieldAt(pointX, pointY);
                            for (const auto& sheet : netMmfWallSheets) {
                                MagneticFieldStrengthMmfBoundaryModel::screen_sheet(sheet, pointX, pointY, screeningStrips, inducedFieldPoint.get_turn_index(), 0,
                                                                                    unitX, unitY, screenedSums);
                            }
                            unscreened = std::make_pair(unitX, unitY);
                        }
                        else {
                            unscreened = _fringingEffectModel->get_window_boundary_field_screened(
                                inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1], screeningStrips, inducedFieldPoint.get_turn_index(), screenedSums);
                        }
                        wallScreening = std::make_pair(unscreened, std::move(screenedSums));
                    }
                    std::tie(boundaryFieldX, boundaryFieldY) = wallScreening->first;
                    screenedWallSums = &wallScreening->second;
                }
                if (std::isnan(boundaryFieldX) || std::isnan(boundaryFieldY)) {
                    throw NaNResultException("NaN found in the MMF_BOUNDARY window field");
                }
                totalInducedFieldX += boundaryFieldX * netAmpereTurns;
                totalInducedFieldY += boundaryFieldY * netAmpereTurns;
                totalQuadratureInducedFieldX += boundaryFieldX * netQuadratureAmpereTurns;
                totalQuadratureInducedFieldY += boundaryFieldY * netQuadratureAmpereTurns;
                if (screenedWallSums) {
                    const std::complex<double> netCurrent(netAmpereTurns, netQuadratureAmpereTurns);
                    for (const auto& screenedSum : *screenedWallSums) {
                        auto [transmittedX, transmittedY] = transmit_through_strips(screenedSum, screeningStrips, transmissionPerStrip);
                        totalInducedFieldX += (netCurrent * transmittedX).real();
                        totalInducedFieldY += (netCurrent * transmittedY).real();
                        totalQuadratureInducedFieldX += (netCurrent * transmittedX).imag();
                        totalQuadratureInducedFieldY += (netCurrent * transmittedY).imag();
                    }
                }
            }
            ComplexFieldPoint complexFieldPoint;
            complexFieldPoint.set_point(inducedFieldPoint.get_point());
            complexFieldPoint.set_real(totalInducedFieldX);
            complexFieldPoint.set_imaginary(totalInducedFieldY);
            if (inducedFieldPoint.get_turn_index()) {
                complexFieldPoint.set_turn_index(inducedFieldPoint.get_turn_index().value());
            }
            if (inducedFieldPoint.get_label()) {
                complexFieldPoint.set_label(inducedFieldPoint.get_label().value());
            }
            ComplexFieldPoint quadratureFieldPoint(complexFieldPoint);
            quadratureFieldPoint.set_real(totalQuadratureInducedFieldX);
            quadratureFieldPoint.set_imaginary(totalQuadratureInducedFieldY);
            fieldPoints.push_back(complexFieldPoint);
            quadratureFieldPoints.push_back(quadratureFieldPoint);
        }
        // Handed over by swapping the lists (both fields hold no points yet): a ComplexField has no move constructor.
        complexFieldPerHarmonic[harmonicIndex].get_mutable_data().swap(fieldPoints);
        quadratureComplexFieldPerHarmonic[harmonicIndex].get_mutable_data().swap(quadratureFieldPoints);
    }

    if (!dipoleSites.empty()) {
        // The round turns' eddy reaction (see dipoleSites): per harmonic, solve the sites' fields together, add the dipoles'
        // field at every evaluated point, and drop the hidden site points.
        const size_t numberSites = dipoleSites.size();
        if (numberSites > 4000) {
            throw NotImplementedException("Round-wire eddy reaction: " + std::to_string(numberSites) + " round crossings exceed the dense solve (4000)");
        }
        const double temperature = operatingPoint.get_conditions().get_ambient_temperature();
        // The dipole field at (dx, dy) from the site per unit (D a^2 H): [[u, v], [v, -u]] H, u = (dx^2 - dy^2) / r^4, v = 2 dx dy / r^4.
        auto kernel = [](double dx, double dy) {
            const double r2 = dx * dx + dy * dy;
            const double r4 = r2 * r2;
            return std::pair<double, double>{(dx * dx - dy * dy) / r4, 2 * dx * dy / r4};
        };
        // The field at a point per unit moment of a dipole at (x, y), row-major. In a round-post window a turn is a ring, and
        // so is its dipole: the currents' own field is a ring's there, and the post and outer wall answer rings (ABT #3603).
        auto dipole_kernel = [&](double x, double y, double pointX, double pointY) {
            if (axisymmetricWindow) {
                return axisymmetric_ring_dipole_kernel(x, y, pointX, pointY);
            }
            const auto [u, v] = kernel(pointX - x, pointY - y);
            return std::array<double, 4>{u, v, v, -u};
        };
        // The field at a point from an image per unit moment of the site it answers: K M.
        auto image_kernel = [&](const DipoleImage& image, double pointX, double pointY) {
            const auto k = dipole_kernel(image.x, image.y, pointX, pointY);
            const auto& m = image.moment;
            return std::array<double, 4>{k[0] * m[0] + k[1] * m[2], k[0] * m[1] + k[1] * m[3], k[2] * m[0] + k[3] * m[2], k[2] * m[1] + k[3] * m[3]};
        };
        Eigen::MatrixXd siteCoupling;  // built on first use, see below
        // In a round-post window, the post face's and outer wall's answer (p and q of each mode) per unit moment of each site.
        Eigen::MatrixXd wallAnswerPerMoment;
        Eigen::MatrixXd slotCurrentsPerMoment;  // and its gap mouths' piece currents (RingSlotCorrection)
        // The sites' moments per harmonic (empty where the harmonic adds no reaction).
        std::vector<std::vector<std::complex<double>>> momentXPerHarmonic(complexFieldPerHarmonic.size());
        std::vector<std::vector<std::complex<double>>> momentYPerHarmonic(complexFieldPerHarmonic.size());
        for (size_t harmonicIndex = 0; harmonicIndex < complexFieldPerHarmonic.size(); ++harmonicIndex) {
            auto& inPhaseData = complexFieldPerHarmonic[harmonicIndex].get_mutable_data();
            auto& quadratureData = quadratureComplexFieldPerHarmonic[harmonicIndex].get_mutable_data();
            const double frequency = complexFieldPerHarmonic[harmonicIndex].get_frequency();
            // A site reading a point of its turn finds it by turn and position; the others take the hidden "dipolesite" points,
            // appended in site order above.
            constexpr size_t unassigned = std::numeric_limits<size_t>::max();
            std::vector<size_t> sitePointIndex(numberSites, unassigned);
            size_t nextHiddenSite = 0;
            size_t assignedSites = 0;
            for (size_t pointIndex = 0; pointIndex < inPhaseData.size(); ++pointIndex) {
                const auto& point = inPhaseData[pointIndex];
                const auto& label = point.get_label();
                if (label && label.value() == "dipolesite") {
                    while (nextHiddenSite < numberSites && dipoleSiteReadsTurnPoint[nextHiddenSite]) {
                        ++nextHiddenSite;
                    }
                    if (nextHiddenSite < numberSites) {
                        sitePointIndex[nextHiddenSite++] = pointIndex;
                        ++assignedSites;
                    }
                    continue;
                }
                if (!point.get_turn_index() || (label && (label.value() == "widthsample" || label.value() == "cellsample"))) {
                    continue;
                }
                auto found = siteByCrossing.find(std::make_tuple(static_cast<int64_t>(point.get_turn_index().value()), point.get_point()[0], point.get_point()[1]));
                if (found != siteByCrossing.end() && dipoleSiteReadsTurnPoint[found->second] && sitePointIndex[found->second] == unassigned) {
                    sitePointIndex[found->second] = pointIndex;
                    ++assignedSites;
                }
            }
            if (assignedSites != numberSites) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Round-wire eddy reaction: " + std::to_string(assignedSites) +
                                           " of the " + std::to_string(numberSites) + " round crossings were evaluated");
            }
            if (!(frequency > 0)) {
                continue;
            }
            Eigen::VectorXcd external(2 * numberSites);
            for (size_t site = 0; site < numberSites; ++site) {
                const auto& inPhase = inPhaseData[sitePointIndex[site]];
                const auto& quadrature = quadratureData[sitePointIndex[site]];
                external(2 * site) = std::complex<double>(inPhase.get_real(), quadrature.get_real());
                external(2 * site + 1) = std::complex<double>(inPhase.get_imaginary(), quadrature.get_imaginary());
            }
            // The polarisability depends on the wire and the frequency only: once per winding.
            std::vector<std::optional<std::complex<double>>> polarisabilityPerWinding(_wirePerWinding.size());
            std::vector<std::complex<double>> polarisability(numberSites);
            for (size_t site = 0; site < numberSites; ++site) {
                auto& perWinding = polarisabilityPerWinding[dipoleSites[site].windingIndex];
                if (!perWinding) {
                    const double skinDepth = WindingSkinEffectLosses::calculate_skin_depth(_wirePerWinding[dipoleSites[site].windingIndex], frequency, temperature);
                    const std::complex<double> x = std::complex<double>(1, -1) * dipoleSites[site].radius / skinDepth;
                    // J1(x) / J0(x) by backward recurrence of the ratios J_n / J_{n-1} = 1 / (2 n / x - J_{n+1} / J_n).
                    std::complex<double> ratio = 0;
                    for (int order = static_cast<int>(std::abs(x)) + 40; order >= 1; --order) {
                        ratio = 1.0 / (2.0 * order / x - ratio);
                    }
                    perWinding = (2.0 * ratio / x - 1.0) * dipoleSites[site].radius * dipoleSites[site].radius;
                }
                polarisability[site] = perWinding.value();
            }
            // The couplings are geometry only: the real matrix K (H at site s per unit moment of site t, the image terms
            // included) is built once, on the first harmonic that solves, and the system of every harmonic is
            // (I - K diag(p)) H = H0. K holds half the memory of the complex system and is shared by all harmonics.
            if (siteCoupling.size() == 0) {
                siteCoupling = Eigen::MatrixXd::Zero(2 * numberSites, 2 * numberSites);
                for (size_t site = 0; site < numberSites; ++site) {
                    for (size_t other = 0; other < numberSites; ++other) {
                        if (other == site || dipoleSites[other].region != dipoleSites[site].region) {
                            continue;
                        }
                        const double siteDx = dipoleSites[site].x - dipoleSites[other].x;
                        const double siteDy = dipoleSites[site].y - dipoleSites[other].y;
                        if (siteDx * siteDx + siteDy * siteDy < dipoleSites[other].radius * dipoleSites[other].radius) {
                            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Round-wire eddy reaction: crossings of turns " +
                                                       std::to_string(dipoleSites[site].turnIndex) + " and " + std::to_string(dipoleSites[other].turnIndex) +
                                                       " overlap at (" + std::to_string(dipoleSites[site].x) + ", " + std::to_string(dipoleSites[site].y) + ") and (" +
                                                       std::to_string(dipoleSites[other].x) + ", " + std::to_string(dipoleSites[other].y) + ")");
                        }
                        const auto k = dipole_kernel(dipoleSites[other].x, dipoleSites[other].y, dipoleSites[site].x, dipoleSites[site].y);
                        siteCoupling(2 * site, 2 * other) += k[0];
                        siteCoupling(2 * site, 2 * other + 1) += k[1];
                        siteCoupling(2 * site + 1, 2 * other) += k[2];
                        siteCoupling(2 * site + 1, 2 * other + 1) += k[3];
                    }
                    for (const auto& image : dipoleImages) {
                        if (dipoleSites[image.site].region != dipoleSites[site].region) {
                            continue;
                        }
                        const auto k = image_kernel(image, dipoleSites[site].x, dipoleSites[site].y);
                        siteCoupling(2 * site, 2 * image.site) += k[0];
                        siteCoupling(2 * site, 2 * image.site + 1) += k[1];
                        siteCoupling(2 * site + 1, 2 * image.site) += k[2];
                        siteCoupling(2 * site + 1, 2 * image.site + 1) += k[3];
                    }
                }
                if (axisymmetricWindow) {
                    // A round-post window's mesh images a turn in the plates only. The post face and the outer wall answer a
                    // dipole with the same correction field that answers a ring (ABT #3603), here one column per unit moment:
                    // the product of the modes each site reads and the modes each unit moment raises.
                    std::vector<AxisymmetricWindow::PointBasis> basisPerSite;
                    basisPerSite.reserve(numberSites);
                    size_t modes = 0;
                    for (const auto& site : dipoleSites) {
                        basisPerSite.push_back(axisymmetricWindow->basis_at(site.x, site.y));
                        modes = std::max(modes, basisPerSite.back().modes);
                    }
                    Eigen::MatrixXd read = Eigen::MatrixXd::Zero(2 * numberSites, 2 * modes);
                    std::vector<std::array<AxisymmetricWindow::Correction, 2>> answerPerSite;
                    answerPerSite.reserve(numberSites);
                    size_t answeringModes = modes;
                    for (const auto& site : dipoleSites) {
                        auto radialMismatch = axisymmetricWindow->empty_mismatch();
                        auto axialMismatch = axisymmetricWindow->empty_mismatch();
                        axisymmetricWindow->add_unit_ring_dipoles(radialMismatch, axialMismatch, site.x, site.y);
                        answerPerSite.push_back({axisymmetricWindow->solve(radialMismatch), axisymmetricWindow->solve(axialMismatch)});
                        answeringModes = std::max({answeringModes, answerPerSite.back()[0].modes, answerPerSite.back()[1].modes});
                    }
                    wallAnswerPerMoment = Eigen::MatrixXd::Zero(2 * answeringModes, 2 * numberSites);
                    for (size_t site = 0; site < numberSites; ++site) {
                        const auto& basis = basisPerSite[site];
                        for (size_t mode = 1; mode <= basis.modes; ++mode) {
                            read(2 * site, 2 * mode - 2) = basis.radialP[mode];
                            read(2 * site, 2 * mode - 1) = basis.radialQ[mode];
                            read(2 * site + 1, 2 * mode - 2) = basis.axialP[mode];
                            read(2 * site + 1, 2 * mode - 1) = basis.axialQ[mode];
                        }
                        for (size_t direction = 0; direction < 2; ++direction) {
                            const auto& answer = answerPerSite[site][direction];
                            for (size_t mode = 1; mode <= answer.modes; ++mode) {
                                wallAnswerPerMoment(2 * mode - 2, 2 * site + direction) = answer.p[mode];
                                wallAnswerPerMoment(2 * mode - 1, 2 * site + direction) = answer.q[mode];
                            }
                        }
                    }
                    siteCoupling.noalias() += read * wallAnswerPerMoment.topRows(2 * modes);
                    if (ringSlotCorrection) {
                        // Where a gap's mouth opens in the post or the outer wall, what the solid face's answer lacks.
                        Eigen::MatrixXd pieceFieldPerSite(2 * numberSites, ringSlotCorrection->number_pieces());
                        slotCurrentsPerMoment.resize(ringSlotCorrection->number_pieces(), 2 * numberSites);
                        for (size_t site = 0; site < numberSites; ++site) {
                            pieceFieldPerSite.middleRows(2 * site, 2) = ringSlotCorrection->piece_fields(axisymmetricWindow.value(), basisPerSite[site], dipoleSites[site].x, dipoleSites[site].y);
                            slotCurrentsPerMoment.middleCols(2 * site, 2) = ringSlotCorrection->currents_per_moment(dipoleSites[site].x, dipoleSites[site].y);
                        }
                        siteCoupling.noalias() += pieceFieldPerSite * slotCurrentsPerMoment;
                    }
                }
            }
            if (!external.allFinite()) {
                for (size_t site = 0; site < numberSites; ++site) {
                    if (!std::isfinite(std::abs(external(2 * site))) || !std::isfinite(std::abs(external(2 * site + 1)))) {
                        throw NaNResultException("Round-wire eddy reaction: the field at the crossing of turn " + std::to_string(dipoleSites[site].turnIndex) +
                                                 " at (" + std::to_string(dipoleSites[site].x) + ", " + std::to_string(dipoleSites[site].y) + ") is not finite");
                    }
                }
            }
            if (external.isZero(0)) {
                continue;  // no field at any site (a harmonic no winding carries): no moments, no reaction
            }
            // GMRES on (I - K diag(p)) H = H0 to a relative residual of dipoleSolveTolerance. The system is the identity
            // plus the sites' mutual reaction, so it converges in few iterations; a dense LU cost (2N)^3 per harmonic.
            Eigen::VectorXcd polarisabilityPerRow(2 * numberSites);
            for (size_t site = 0; site < numberSites; ++site) {
                polarisabilityPerRow(2 * site) = polarisability[site];
                polarisabilityPerRow(2 * site + 1) = polarisability[site];
            }
            auto apply_system = [&](const Eigen::VectorXcd& field) -> Eigen::VectorXcd {
                const Eigen::VectorXcd moments = polarisabilityPerRow.cwiseProduct(field);
                const Eigen::VectorXd reactionReal = siteCoupling * moments.real();
                const Eigen::VectorXd reactionImaginary = siteCoupling * moments.imag();
                Eigen::VectorXcd result = field;
                for (Eigen::Index row = 0; row < result.size(); ++row) {
                    result(row) -= std::complex<double>(reactionReal(row), reactionImaginary(row));
                }
                return result;
            };
            const Eigen::VectorXcd fieldAtSites = solve_gmres(apply_system, external, dipoleSolveTolerance, "Round-wire eddy reaction");
            auto& momentX = momentXPerHarmonic[harmonicIndex];
            auto& momentY = momentYPerHarmonic[harmonicIndex];
            momentX.resize(numberSites);
            momentY.resize(numberSites);
            for (size_t site = 0; site < numberSites; ++site) {
                momentX[site] = polarisability[site] * fieldAtSites(2 * site);
                momentY[site] = polarisability[site] * fieldAtSites(2 * site + 1);
            }
        }
        // The dipoles' field at every evaluated point. The points are the same at every harmonic, so each point's kernels
        // are evaluated once and applied to every harmonic's moments, summed per harmonic in the same order as before.
        std::vector<size_t> reactingHarmonics;
        for (size_t harmonicIndex = 0; harmonicIndex < complexFieldPerHarmonic.size(); ++harmonicIndex) {
            if (!momentXPerHarmonic[harmonicIndex].empty()) {
                reactingHarmonics.push_back(harmonicIndex);
            }
        }
        if (!reactingHarmonics.empty()) {
            const auto& referenceData = complexFieldPerHarmonic[reactingHarmonics[0]].get_data();
            for (size_t harmonicIndex : reactingHarmonics) {
                const auto& data = complexFieldPerHarmonic[harmonicIndex].get_data();
                if (data.size() != referenceData.size() || quadratureComplexFieldPerHarmonic[harmonicIndex].get_data().size() != referenceData.size()) {
                    throw CalculationException(ErrorCode::CALCULATION_ERROR, "Round-wire eddy reaction: the evaluated points differ between harmonics");
                }
                for (size_t pointIndex = 0; pointIndex < data.size(); ++pointIndex) {
                    if (data[pointIndex].get_point() != referenceData[pointIndex].get_point()) {
                        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Round-wire eddy reaction: evaluated point " + std::to_string(pointIndex) +
                                                   " moves between harmonics");
                    }
                }
            }
            struct DipoleTerm {
                size_t site;
                std::array<double, 4> kernel;
            };
            std::vector<DipoleTerm> dipoleTerms;
            // The round-post window's cylinders (see siteCoupling): their answer to all the moments of a harmonic together,
            // in phase and in quadrature.
            std::vector<std::array<AxisymmetricWindow::Correction, 2>> wallAnswerPerHarmonic(axisymmetricWindow ? complexFieldPerHarmonic.size() : 0);
            std::vector<Eigen::MatrixXd> slotCurrentsPerHarmonic(ringSlotCorrection ? complexFieldPerHarmonic.size() : 0);
            if (axisymmetricWindow) {
                for (size_t harmonicIndex : reactingHarmonics) {
                    Eigen::MatrixXd moments(2 * numberSites, 2);  // in phase, in quadrature
                    for (size_t site = 0; site < numberSites; ++site) {
                        const auto& momentX = momentXPerHarmonic[harmonicIndex][site];
                        const auto& momentY = momentYPerHarmonic[harmonicIndex][site];
                        moments(2 * site, 0) = momentX.real();
                        moments(2 * site, 1) = momentX.imag();
                        moments(2 * site + 1, 0) = momentY.real();
                        moments(2 * site + 1, 1) = momentY.imag();
                    }
                    const Eigen::MatrixXd answer = wallAnswerPerMoment * moments;
                    if (ringSlotCorrection) {
                        slotCurrentsPerHarmonic[harmonicIndex] = slotCurrentsPerMoment * moments;
                    }
                    for (size_t part = 0; part < 2; ++part) {
                        auto& correction = wallAnswerPerHarmonic[harmonicIndex][part];
                        correction.modes = static_cast<size_t>(answer.rows()) / 2;
                        correction.p.assign(correction.modes + 1, 0.0);
                        correction.q.assign(correction.modes + 1, 0.0);
                        for (size_t mode = 1; mode <= correction.modes; ++mode) {
                            correction.p[mode] = answer(2 * mode - 2, part);
                            correction.q[mode] = answer(2 * mode - 1, part);
                        }
                    }
                }
            }
            for (size_t pointIndex = 0; pointIndex < referenceData.size(); ++pointIndex) {
                const double pointX = referenceData[pointIndex].get_point()[0];
                const double pointY = referenceData[pointIndex].get_point()[1];
                const auto pointRegion = dipole_region_of(pointX, pointY);
                dipoleTerms.clear();
                for (size_t site = 0; site < numberSites; ++site) {
                    if (dipoleSites[site].region != pointRegion) {
                        continue;
                    }
                    const double dx = pointX - dipoleSites[site].x;
                    const double dy = pointY - dipoleSites[site].y;
                    if (dx * dx + dy * dy < dipoleSites[site].radius * dipoleSites[site].radius) {
                        continue;  // inside the wire: its own field there is its skin model's
                    }
                    dipoleTerms.push_back({site, dipole_kernel(dipoleSites[site].x, dipoleSites[site].y, pointX, pointY)});
                }
                for (const auto& image : dipoleImages) {
                    if (dipoleSites[image.site].region != pointRegion) {
                        continue;
                    }
                    dipoleTerms.push_back({image.site, image_kernel(image, pointX, pointY)});
                }
                std::optional<AxisymmetricWindow::PointBasis> wallBasis;
                Eigen::Matrix2Xd pieceFields;
                if (axisymmetricWindow && axisymmetricWindow->contains(std::abs(pointX), pointY)) {
                    wallBasis = axisymmetricWindow->basis_at(std::abs(pointX), pointY);
                    if (ringSlotCorrection) {
                        pieceFields = ringSlotCorrection->piece_fields(axisymmetricWindow.value(), wallBasis.value(), std::abs(pointX), pointY);
                    }
                }
                for (size_t harmonicIndex : reactingHarmonics) {
                    const auto& momentX = momentXPerHarmonic[harmonicIndex];
                    const auto& momentY = momentYPerHarmonic[harmonicIndex];
                    std::complex<double> reactionX = 0;
                    std::complex<double> reactionY = 0;
                    for (const auto& term : dipoleTerms) {
                        const auto& k = term.kernel;
                        reactionX += k[0] * momentX[term.site] + k[1] * momentY[term.site];
                        reactionY += k[2] * momentX[term.site] + k[3] * momentY[term.site];
                    }
                    if (wallBasis) {
                        auto [inPhaseR, inPhaseZ] = AxisymmetricWindow::correction_field(wallAnswerPerHarmonic[harmonicIndex][0], wallBasis.value());
                        auto [quadratureR, quadratureZ] = AxisymmetricWindow::correction_field(wallAnswerPerHarmonic[harmonicIndex][1], wallBasis.value());
                        if (ringSlotCorrection) {
                            const Eigen::Matrix2d slotField = pieceFields * slotCurrentsPerHarmonic[harmonicIndex];
                            inPhaseR += slotField(0, 0);
                            inPhaseZ += slotField(1, 0);
                            quadratureR += slotField(0, 1);
                            quadratureZ += slotField(1, 1);
                        }
                        const double side = pointX < 0 ? -1.0 : 1.0;
                        reactionX += std::complex<double>(side * inPhaseR, side * quadratureR);
                        reactionY += std::complex<double>(inPhaseZ, quadratureZ);
                    }
                    auto& inPhase = complexFieldPerHarmonic[harmonicIndex].get_mutable_data()[pointIndex];
                    auto& quadrature = quadratureComplexFieldPerHarmonic[harmonicIndex].get_mutable_data()[pointIndex];
                    inPhase.set_real(inPhase.get_real() + reactionX.real());
                    inPhase.set_imaginary(inPhase.get_imaginary() + reactionY.real());
                    quadrature.set_real(quadrature.get_real() + reactionX.imag());
                    quadrature.set_imaginary(quadrature.get_imaginary() + reactionY.imag());
                }
            }
        }
        auto is_site = [](const ComplexFieldPoint& point) { return point.get_label() && point.get_label().value() == "dipolesite"; };
        for (size_t harmonicIndex = 0; harmonicIndex < complexFieldPerHarmonic.size(); ++harmonicIndex) {
            auto& inPhaseData = complexFieldPerHarmonic[harmonicIndex].get_mutable_data();
            auto& quadratureData = quadratureComplexFieldPerHarmonic[harmonicIndex].get_mutable_data();
            inPhaseData.erase(std::remove_if(inPhaseData.begin(), inPhaseData.end(), is_site), inPhaseData.end());
            quadratureData.erase(std::remove_if(quadratureData.begin(), quadratureData.end(), is_site), quadratureData.end());
        }
    }

    // ABT #1304: with exact flat inducing turns the width samples took the complete field (see exactFlatInducing);
    // say so, so a proximity model can read the parallel component off them too.
    if (exactFlatInducing) {
        for (auto* fields : {&complexFieldPerHarmonic, &quadratureComplexFieldPerHarmonic}) {
            for (auto& field : *fields) {
                for (auto& point : field.get_mutable_data()) {
                    if (point.get_label() && point.get_label().value() == "widthsample") {
                        point.set_label("fullwidthsample");
                    }
                }
            }
        }
    }
    WindingWindowMagneticStrengthFieldPhasorOutput windingWindowMagneticStrengthFieldOutput;
    windingWindowMagneticStrengthFieldOutput.set_field_per_frequency(complexFieldPerHarmonic);
    windingWindowMagneticStrengthFieldOutput.set_quadrature_field_per_frequency(quadratureComplexFieldPerHarmonic);
    windingWindowMagneticStrengthFieldOutput.set_method_used(to_string(_magneticFieldStrengthModel));
    windingWindowMagneticStrengthFieldOutput.set_origin(ResultOrigin::SIMULATION);
    return windingWindowMagneticStrengthFieldOutput;
}

std::pair<double, double> MagneticFieldStrengthBinnsLawrensonModel::get_magnetic_field_strength_components_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex) {
    double Hx;
    double Hy;

    double distanceX = inducingFieldPoint.get_point()[0] - inducedFieldPoint.get_point()[0];
    double distanceY = inducingFieldPoint.get_point()[1] - inducedFieldPoint.get_point()[1];

    bool computeRectangularFiled = false;

    if (inducingWireIndex) {
        if (_wirePerWinding[inducingWireIndex.value()].get_type() != WireType::ROUND && _wirePerWinding[inducingWireIndex.value()].get_type() != WireType::LITZ) {
            computeRectangularFiled = true;
        }
        else {
            double wireRadius = _wireMaxOuterWidth[inducingWireIndex.value()] / 2;
            // Inside the wire the current enclosed at radius r is I r^2 / R^2 (uniform density), so the
            // field is I r / (2 pi R^2). It was zeroed, which dropped the conductor's own stored energy from
            // the leakage integral (ABT #1240).
            double divisor = 2 * std::numbers::pi * std::max(pow(distanceY, 2) + pow(distanceX, 2), wireRadius * wireRadius);
            Hx = -inducingFieldPoint.get_value() * (distanceY) / divisor;
            Hy = inducingFieldPoint.get_value() * (distanceX) / divisor;
            // A round-post window: the turn is a ring. Inside the wire the planar interior field stands (a ring is a
            // line on the scale of its own section).
            if (_axisymmetricWindow && pow(distanceY, 2) + pow(distanceX, 2) > wireRadius * wireRadius) {
                std::tie(Hx, Hy) = axisymmetric_ring_field(inducingFieldPoint.get_value(), inducingFieldPoint.get_point()[0], inducingFieldPoint.get_point()[1],
                                                           inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1]);
            }
            if (std::isnan(Hx) || std::isnan(Hy)) {
                throw NaNResultException("NaN found in Binns Lawrenson's model for magnetic field");
            }
        }
    }
    else {
        double divisor = 2 * std::numbers::pi * (pow(distanceY, 2) + pow(distanceX, 2));
        Hx = -inducingFieldPoint.get_value() * (distanceY) / divisor;
        Hy = inducingFieldPoint.get_value() * (distanceX) / divisor;
        if (_axisymmetricWindow) {
            std::tie(Hx, Hy) = axisymmetric_ring_field(inducingFieldPoint.get_value(), inducingFieldPoint.get_point()[0], inducingFieldPoint.get_point()[1],
                                                       inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1]);
        }
        if (std::isnan(Hx) || std::isnan(Hy)) {
            throw NaNResultException("NaN found in Binns Lawrenson's model for magnetic field");
        }
    }


    if (computeRectangularFiled) {
        double a = resolve_dimensional_values(_wirePerWinding[inducingWireIndex.value()].get_conducting_width().value()) / 2;
        double b = resolve_dimensional_values(_wirePerWinding[inducingWireIndex.value()].get_conducting_height().value()) / 2;
        double x = inducedFieldPoint.get_point()[0] - inducingFieldPoint.get_point()[0];
        double y = inducedFieldPoint.get_point()[1] - inducingFieldPoint.get_point()[1];

        if (inducingFieldPoint.get_rotation()) {
            double modulo = hypot(x, y);
            double currentAngle = atan2(y, x);
            double turnAngle = inducingFieldPoint.get_rotation().value() / 180 * std::numbers::pi;
            if (currentAngle < 0) {
                currentAngle += 2 * std::numbers::pi;
            }
            double totalAngle = currentAngle - turnAngle;

            x = modulo * cos(totalAngle);
            y = modulo * sin(totalAngle);
        }

        // Field of a uniform current I over the rectangle |x'| < a, |y'| < b, from the double integral of the
        // line-current kernel. With u = x - x', v = y - y' and P(u, v) = u ln(u^2 + v^2) / 2 + v atan(u / v), a
        // primitive of v / (u^2 + v^2) du dv, Hx = J/(2 pi) S(u, v) and Hy = -J/(2 pi) S(v, u) in this model's sign
        // convention (the filament branch above), S being P summed over the four corners. It is exact inside the
        // conductor too. The previous atan/log form with quadrant corrections (identical outside, to 1e-6 on 2e4
        // random points) zeroed the field in the copper, which dropped the tracks' own energy from the planar
        // leakage integral (ABT #1240).
        // Evaluated by RectangleFieldKernel (ABT #1645): the same closed form, with the multipole series far away.
        // The kernel's moments depend only on the conductor, so the last one built is reused (per thread).
        thread_local RectangleFieldKernel lastKernel;
        if (lastKernel.a != a || lastKernel.b != b) {
            lastKernel = RectangleFieldKernel(a, b);
        }
        std::tie(Hx, Hy) = lastKernel.field(x, y, inducingFieldPoint.get_value());
        if (_axisymmetricWindow && !inducingFieldPoint.get_rotation()) {
            // A round-post window: the planar rectangle plus the ring's curvature part, read at the conductor's centre.
            auto [curvatureX, curvatureY] = axisymmetric_rectangle_curvature_field(inducingFieldPoint.get_value(), inducingFieldPoint.get_point()[0],
                                                                                   inducingFieldPoint.get_point()[1], a, b, 0.0,
                                                                                   inducedFieldPoint.get_point()[0], inducedFieldPoint.get_point()[1]);
            Hx += curvatureX;
            Hy += curvatureY;
        }
        if (std::isnan(Hx) || std::isnan(Hy)) {
            throw NaNResultException("NaN found in Binns Lawrenson's model for magnetic field");
        }
    }


    if (inducingFieldPoint.get_rotation()) {
        double modulo = hypot(Hx, Hy);
        double currentAngle = atan2(Hy, Hx);
        if (currentAngle < 0) {
            currentAngle += 2 * std::numbers::pi;
        }
        double turnAngle = inducingFieldPoint.get_rotation().value() / 180 * std::numbers::pi;
        double totalAngle = currentAngle + turnAngle;
        Hx = modulo * cos(totalAngle);
        Hy = modulo * sin(totalAngle);
        if (std::isnan(Hx) || std::isnan(Hy)) {
            throw NaNResultException("NaN found in Binns Lawrenson's model for magnetic field");
        }
    }

    return {Hx, Hy};
}

ComplexFieldPoint MagneticFieldStrengthBinnsLawrensonModel::get_magnetic_field_strength_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex) {
    auto [Hx, Hy] = get_magnetic_field_strength_components_between_two_points(inducingFieldPoint, inducedFieldPoint, inducingWireIndex);
    ComplexFieldPoint complexFieldPoint;
    complexFieldPoint.set_imaginary(Hy);
    complexFieldPoint.set_point(inducedFieldPoint.get_point());
    complexFieldPoint.set_real(Hx);
    if (inducedFieldPoint.get_turn_index()) {
        complexFieldPoint.set_turn_index(inducedFieldPoint.get_turn_index().value());
    }
    if (inducedFieldPoint.get_turn_length()) {
        complexFieldPoint.set_turn_length(inducedFieldPoint.get_turn_length().value());
    }
    return complexFieldPoint;   
}

// ABT #376: Dowell's one-dimensional field (see the class comment in the header). The layers are
// assumed to span the winding breadth b, so the field is PARALLEL to them and depends only on the
// ampere-turns enclosed between the induced point and the zero-field boundary. Per inducing
// conductor that is a step: the conductor's own I/b is felt on one side of it and nothing on the
// other, so summing over the conductors of a layered winding rebuilds Dowell's MMF staircase.
//
// Orientation: MKF's concentric windows stack layers along x (radial) with the field running
// along y (axial), which is Dowell's own arrangement, so the step is taken on the x coordinate
// and the field is returned on y. Toroidal/other layouts are not Dowell's geometry and the
// caller should choose a two-dimensional model there.
ComplexFieldPoint MagneticFieldStrengthDowellModel::get_magnetic_field_strength_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex) {
    ComplexFieldPoint magneticFieldStrengthPoint;
    magneticFieldStrengthPoint.set_point(inducedFieldPoint.get_point());
    if (inducedFieldPoint.get_label()) {
        magneticFieldStrengthPoint.set_label(inducedFieldPoint.get_label().value());
    }

    // Without a breadth there is no Dowell field to speak of; refusing beats inventing one.
    if (_windingWindowBreadth <= 0) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Dowell's field model needs the winding breadth (the window dimension parallel to the "
            "layers); none was supplied, so H = MMF / b is undefined");
    }

    double inducingRadialPosition = inducingFieldPoint.get_point()[0];
    double inducedRadialPosition = inducedFieldPoint.get_point()[0];
    double fieldStep = inducingFieldPoint.get_value() / _windingWindowBreadth;

    // The conductor contributes to points OUTSIDE it (further from the zero-field boundary) and
    // not to points inside. On the conductor itself the enclosed fraction is taken as half, which
    // is Dowell's own treatment of the layer carrying the current.
    double contribution;
    if (inducedRadialPosition > inducingRadialPosition) {
        contribution = fieldStep;
    }
    else if (inducedRadialPosition < inducingRadialPosition) {
        contribution = 0;
    }
    else {
        contribution = fieldStep / 2;
    }

    magneticFieldStrengthPoint.set_real(0);
    magneticFieldStrengthPoint.set_imaginary(contribution);
    return magneticFieldStrengthPoint;
}

std::pair<double, double> MagneticFieldStrengthLammeranerModel::get_magnetic_field_strength_components_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex) {
    if (inducingWireIndex && _wirePerWinding[inducingWireIndex.value()].get_type() != WireType::ROUND && _wirePerWinding[inducingWireIndex.value()].get_type() != WireType::LITZ) {
        auto complexFieldPoint = MagneticFieldStrengthBinnsLawrensonModel().get_magnetic_field_strength_between_two_points(inducingFieldPoint, inducedFieldPoint);
        return {complexFieldPoint.get_real(), complexFieldPoint.get_imaginary()};
    }

    double turnLength = 1;
    if (inducingFieldPoint.get_turn_length()) {
        turnLength = inducingFieldPoint.get_turn_length().value();
    }
    const auto& inducedPoint = inducedFieldPoint.get_point();
    const auto& inducingPoint = inducingFieldPoint.get_point();
    double distanceX = inducedPoint[0] - inducingPoint[0];
    double distanceY = inducedPoint[1] - inducingPoint[1];
    double distance = hypot(distanceY, distanceX);

    if (inducingWireIndex && distance < _wireMaxOuterWidth[inducingWireIndex.value()] / 2) {
        return {0, 0};
    }

    // The azimuthal field of a line current. Its unit vector is (cos(angle + pi/2),
    // sin(angle + pi/2)) with angle = atan2(dy, dx), which is (-dy, dx) / distance: the same
    // direction without an atan2, a cos and a sin per point pair. The leading minus in the
    // module gives the same clockwise field a line current has in the Binns-Lawrenson model.
    // The finite-turn-length factor L / hypot(L, d) is the conductor's own: a turn is a segment of length L. An image
    // (the core's reply to a turn, in a wall or a toroid's ring) is part of the 2-D mu -> inf construction and keeps the
    // pure 2-D field, so the image lattice stays neutral with its wall sheets (it drifted 11.7-19 % off neutral on a
    // 40-turn E 42 when the images faded with distance too).
    const bool image = region_of_inducing_label(inducingFieldPoint.get_label()).second;
    const double finiteLengthFactor = image ? 1.0 : turnLength / hypot(turnLength, distance);
    double magneticFiledStrengthModule = -inducingFieldPoint.get_value() / 2 / std::numbers::pi / distance * finiteLengthFactor;
    double Hx;
    double Hy;
    if (distance > 0) {
        Hx = magneticFiledStrengthModule * (-distanceY / distance);
        Hy = magneticFiledStrengthModule * (distanceX / distance);
    }
    else {
        // Coincident points (only reachable for a non-turn source): angle = atan2(0, 0) = 0.
        Hx = magneticFiledStrengthModule * cos(std::numbers::pi / 2);
        Hy = magneticFiledStrengthModule * sin(std::numbers::pi / 2);
    }

    if (std::isnan(Hx) || std::isnan(Hy)) {
        throw NaNResultException("NaN found in Lammeraner's model for magnetic field");
    }
    return {Hx, Hy};
}

ComplexFieldPoint MagneticFieldStrengthLammeranerModel::get_magnetic_field_strength_between_two_points(const FieldPoint& inducingFieldPoint, const FieldPoint& inducedFieldPoint, std::optional<size_t> inducingWireIndex) {
    auto [Hx, Hy] = get_magnetic_field_strength_components_between_two_points(inducingFieldPoint, inducedFieldPoint, inducingWireIndex);

    ComplexFieldPoint complexFieldPoint;
    complexFieldPoint.set_imaginary(Hy);
    complexFieldPoint.set_point(inducedFieldPoint.get_point());
    complexFieldPoint.set_real(Hx);
    if (inducedFieldPoint.get_turn_index()) {
        complexFieldPoint.set_turn_index(inducedFieldPoint.get_turn_index().value());
    }
    if (inducedFieldPoint.get_turn_length()) {
        complexFieldPoint.set_turn_length(inducedFieldPoint.get_turn_length().value());
    }
    return complexFieldPoint;
}

bool MagneticFieldStrengthAlbachModel::is_gap_within_validity_range(CoreGap gap) {
    if (!gap.get_section_dimensions() || !gap.get_coordinates()) {
        return false;
    }
    double rc = gap.get_section_dimensions().value()[0] / 2;
    double xi = gap.get_length() / (2 * rc);
    double x = 1 - 1.05 * xi - 2.88 * pow(xi, 2) - 8.8 * pow(xi, 3);
    double denominator = 0.25 - 1.569 * xi + 4.34 * pow(xi, 2) - 7.042 * pow(xi, 3);
    return x >= 0 && denominator > 0;
}

FieldPoint MagneticFieldStrengthAlbachModel::get_equivalent_inducing_point_for_gap(CoreGap gap, double magneticFieldStrengthGap) {
    if (!gap.get_section_dimensions()) {
        throw GapException("Gap is missing section dimensions");
    }
    if (!gap.get_coordinates()) {
        throw GapException("Gap is missing coordinates");
    }
    double rc = gap.get_section_dimensions().value()[0] / 2;
    double xi = gap.get_length() / (2 * rc);
    double x = 1 - 1.05 * xi - 2.88 * pow(xi, 2) - 8.8 * pow(xi, 3);
    if (x < 0) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something went wrong with Albach method with x");
    }
    // The fitted denominator polynomial crosses zero at xi ~ 0.2755 — BEFORE the x < 0
    // guard above fires (xi ~ 0.42) — so gaps in that band produced a diverging,
    // sign-flipping equivalent fringing current with no error. Albach's fit is only
    // valid for small xi; fail loudly outside it instead of returning garbage.
    double denominator = 0.25 - 1.569 * xi + 4.34 * pow(xi, 2) - 7.042 * pow(xi, 3);
    if (denominator <= 0) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Albach fringing model out of its validity range: gap length / column diameter ratio too large (xi = " + std::to_string(xi) + ")");
    }
    double current = (magneticFieldStrengthGap * gap.get_length()) / denominator;
    double eta = x * rc;

    if (eta > gap.get_section_dimensions().value()[0] / 2) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Something went wrong with Albach method with eta");
    }
    FieldPoint fieldPoint;
    // Position the equivalent wire at distance eta from the center leg axis
    // For center leg gaps (x=0), the wire is placed at radius eta
    // For lateral gaps (x>0 or x<0), adjust based on gap position
    if (gap.get_coordinates().value()[0] > 0) {
        // Gap on positive x side - wire is at gap_x - eta (closer to center)
        fieldPoint.set_point({gap.get_coordinates().value()[0] - eta, gap.get_coordinates().value()[1]});
    }
    else if (gap.get_coordinates().value()[0] < 0) {
        // Gap on negative x side - wire is at gap_x + eta (closer to center)
        fieldPoint.set_point({gap.get_coordinates().value()[0] + eta, gap.get_coordinates().value()[1]});
    }
    else {
        // Center leg gap (x=0) - wire is placed at radius eta from axis
        fieldPoint.set_point({eta, gap.get_coordinates().value()[1]});
    }
    fieldPoint.set_value(current);
    return fieldPoint;
}

// SIGN (ABT #1463). The field returned is the gap's fringing field in the frame of the turn
// kernels, for a POSITIVE magnetizing MMF (into-dot current): flux up (+y) the central leg and
// down (-y) the lateral legs. Every turn kernel (Albach air coil, Binns-Lawrenson, Lammeraner)
// gives +y at the central leg for a positive filament current, so a positive MMF must give a gap
// whose flux runs +y there, and its fringing field is the continuation of that flux.
// Roshen's conformal expression below, taken as written with H_g > 0 and xi the distance from the
// leg surface into the window, reads at the gap mouth (xi -> 0+, dy = 0): Hy = -0.9 H_g, i.e.
// ANTIPARALLEL to the gap's own field; and above the gap centre (dy > 0) its Hx points away from
// the leg, where the flux of a +y gap bends back into the upper pole face (Hx towards the leg). So
// as written it is the field of a gap whose flux runs -y: it is negated for a +y gap. With the old
// sign the fringing field subtracted from the turns' field where the two add, and the cross term
// had the wrong sign: on a synthetic DCM flyback (ETD29, 0.82 mm gap, magnetizing MMF = the
// windings' true net MMF) h = 1 R_ac/R_dc read primary 1.48x / secondary 3.16x OMFEM with the old
// sign and 0.88x / 0.95x with this one.
// A lateral leg's window lies on its -x side and its flux runs -y: the central-leg field is
// mirrored (x -> -x flips Hx) and reversed (both components flip), so Hx keeps the central sign
// and Hy flips. The old code fed the lateral dx < 0 straight into the central expression, whose
// atan branch (m) is built for dx > 0: its Hy jumped from -1.35 H_g to +0.45 H_g across the circle
// of radius l_g/2 around the edge.
ComplexFieldPoint MagneticFieldStrengthRoshenModel::get_magnetic_field_strength_between_gap_and_point(CoreGap gap, double magneticFieldStrengthGap, FieldPoint inducedFieldPoint) {
    bool centralGap = gap.get_coordinates().value()[0] == 0;
    double distanceFromCenterEdgeGapX;
    if (centralGap) {
        distanceFromCenterEdgeGapX = inducedFieldPoint.get_point()[0] - (gap.get_coordinates().value()[0] + gap.get_section_dimensions().value()[0] / 2);
    }
    else {
        // Measured from the lateral leg's window-side surface INTO the window (towards -x).
        distanceFromCenterEdgeGapX = (gap.get_coordinates().value()[0] - gap.get_section_dimensions().value()[0] / 2) - inducedFieldPoint.get_point()[0];
    }
    double distanceFromCenterEdgeGapY = inducedFieldPoint.get_point()[1] - gap.get_coordinates().value()[1];
    double halfGapLength = gap.get_length() / 2;

    double magneticIntensityXDividend = pow(distanceFromCenterEdgeGapX, 2) + pow(distanceFromCenterEdgeGapY - halfGapLength, 2);
    double magneticIntensityXDivisor = pow(distanceFromCenterEdgeGapX, 2) + pow(distanceFromCenterEdgeGapY + halfGapLength, 2);
    double Hx = -0.9 * magneticFieldStrengthGap / 2 / std::numbers::pi * log(magneticIntensityXDividend / magneticIntensityXDivisor);

    double m;
    if (pow(distanceFromCenterEdgeGapX, 2) + pow(distanceFromCenterEdgeGapY, 2) > pow(halfGapLength, 2)) {
        m = 0;
    }
    else {
        m = 1;
    }

    // Roshen's Hy: atan(2 xi l_g / (xi^2 + y^2 - l_g^2)), l_g the HALF gap -- the tangent of the full angle the mouth
    // subtends, atan((y + l_g) / xi) - atan((y - l_g) / xi). With Hx above it is the field of the mouth as a uniform
    // current sheet on the mu -> inf face plus its coincident image, curl-free in the window. MKF had xi l_g (the 2
    // dropped): Hx stayed that sheet's but Hy was nobody's partner, and the window circulation round PQ 26/25 with a
    // 1 mm gap read 1.23 NI instead of NI (Test_Magnetic_Field_Roshen_Gap_Field_Is_Curl_Free).
    double x = distanceFromCenterEdgeGapX * 2 * halfGapLength / (pow(distanceFromCenterEdgeGapX, 2) + pow(distanceFromCenterEdgeGapY, 2) - pow(halfGapLength, 2));
    double Hy = -0.9 * magneticFieldStrengthGap / std::numbers::pi * (atan(x) + m * std::numbers::pi);

    // (Hx, Hy) as written: a gap with flux along -y and its window at +xi (see SIGN above).
    // Central leg, flux +y, window at +x: the negative, (-Hx, -Hy).
    // Lateral leg, flux -y, window at -x: the central field mirrored (-Hx, -Hy) -> (Hx, -Hy),
    // then reversed (flux -y) -> (-Hx, Hy).
    Hx = -Hx;
    if (centralGap) {
        Hy = -Hy;
    }

    ComplexFieldPoint complexFieldPoint;
    complexFieldPoint.set_imaginary(Hy);
    complexFieldPoint.set_point(inducedFieldPoint.get_point());
    complexFieldPoint.set_real(Hx);
    if (inducedFieldPoint.get_turn_index()) {
        complexFieldPoint.set_turn_index(inducedFieldPoint.get_turn_index().value());
    }
    return complexFieldPoint;
}


// ============================================================================
// MagneticFieldStrengthAlbach2DModel Implementation (Air Coil / Biot-Savart)
// ============================================================================

ComplexFieldPoint MagneticFieldStrengthAlbach2DModel::get_magnetic_field_strength_between_two_points(
    const FieldPoint& inducingFieldPoint,
    const FieldPoint& inducedFieldPoint, 
    std::optional<size_t> inducingWireIndex
) {
    // ALBACH model calculates field from all turns at once via calculateTotalFieldAtPoint()
    // This per-turn-pair method should not be called
    (void)inducingFieldPoint;
    (void)inducedFieldPoint;
    (void)inducingWireIndex;
    throw std::runtime_error("ALBACH model does not support per-turn-pair field calculation. Use calculateTotalFieldAtPoint() instead.");
}

std::pair<double, double> MagneticFieldStrengthAlbach2DModel::calculateMagneticField(double r, double z) const {
    // Calculate H directly using analytical Biot-Savart formulas for circular filaments
    // Uses complete elliptic integrals of the first and second kind
    
    // Handle r near zero to avoid division by zero
    if (r < 1e-10) {
        return {0.0, 0.0};
    }
    
    double H_r_total = 0.0;
    double H_z_total = 0.0;
    
    for (const auto& turn : _turns) {
        double I = turn.current;
        if (std::abs(I) < 1e-15) continue;
        
        if (turn.isRectangular()) {
            // Rectangular conductor: use filamentary subdivision
            double width = turn.width;
            double height = turn.height;
            // PERF-001: Adaptive subdivision (3-8) based on dim/skinDepth
            int numR = std::max(3, std::min(8, static_cast<int>(std::ceil(width / turn.skinDepth))));
            int numZ = std::max(3, std::min(8, static_cast<int>(std::ceil(height / turn.skinDepth))));
            double dI = I / (numR * numZ);
            
            for (int ir = 0; ir < numR; ++ir) {
                for (int iz = 0; iz < numZ; ++iz) {
                    double fr = (ir + 0.5) / numR;
                    double fz = (iz + 0.5) / numZ;
                    
                    double rf = turn.r - width/2 + width * fr;
                    double zf = turn.z - height/2 + height * fz;
                    
                    if (rf < 1e-10) continue;
                    
                    // Direct Biot-Savart calculation for circular filament
                    double deltaZ = z - zf;
                    double sumR = r + rf;
                    double diffR = r - rf;
                    
                    double denom = sumR * sumR + deltaZ * deltaZ;
                    if (denom < 1e-20) continue;
                    
                    double k2 = 4 * r * rf / denom;
                    double k = std::sqrt(k2);
                    if (k > 0.999999) k = 0.999999;
                    
                    if (k > 1e-10) {
                        double K_k = std::comp_ellint_1(k);
                        double E_k = std::comp_ellint_2(k);
                        
                        double sqrtDenom = std::sqrt(denom);
                        double denomDiffR = diffR * diffR + deltaZ * deltaZ;
                        
                        if (denomDiffR > 1e-20) {
                            double prefactor = dI / (2 * std::numbers::pi);
                            
                            H_r_total += prefactor * deltaZ / (r * sqrtDenom) * 
                                  (-K_k + E_k * (rf*rf + r*r + deltaZ*deltaZ) / denomDiffR);
                            
                            H_z_total += prefactor / sqrtDenom * 
                                  (K_k + E_k * (rf*rf - r*r - deltaZ*deltaZ) / denomDiffR);
                        }
                    }
                }
            }
        } else {
            // Round wire: single filament
            double r0 = turn.r;
            double z0 = turn.z;
            
            double deltaZ = z - z0;
            double sumR = r + r0;
            double diffR = r - r0;
            
            double denom = sumR * sumR + deltaZ * deltaZ;
            if (denom < 1e-20) continue;
            
            double k2 = 4 * r * r0 / denom;
            double k = std::sqrt(k2);
            if (k > 0.999999) k = 0.999999;
            
            if (k > 1e-10) {
                double K_k = std::comp_ellint_1(k);
                double E_k = std::comp_ellint_2(k);
                
                double sqrtDenom = std::sqrt(denom);
                double denomDiffR = diffR * diffR + deltaZ * deltaZ;
                
                if (denomDiffR > 1e-20) {
                    double prefactor = I / (2 * std::numbers::pi);
                    
                    H_r_total += prefactor * deltaZ / (r * sqrtDenom) * 
                          (-K_k + E_k * (r0*r0 + r*r + deltaZ*deltaZ) / denomDiffR);
                    
                    H_z_total += prefactor / sqrtDenom * 
                          (K_k + E_k * (r0*r0 - r*r - deltaZ*deltaZ) / denomDiffR);
                }
            }
        }
    }
    
    return {H_r_total, H_z_total};
}

ComplexFieldPoint MagneticFieldStrengthAlbach2DModel::calculateTotalFieldAtPoint(FieldPoint inducedFieldPoint) {
    // Extract induced point coordinates - in 2D cross section: [0] = x (radial), [1] = y (axial)
    double r = std::abs(inducedFieldPoint.get_point()[0]);
    double z = inducedFieldPoint.get_point()[1];
    
    // Calculate H field from all turns
    auto [H_r, H_z] = calculateMagneticField(r, z);
    
    // Convert to 2D Cartesian: real = radial (Hx), imaginary = axial (Hy)
    ComplexFieldPoint result;
    result.set_real(H_r);
    result.set_imaginary(H_z);
    result.set_point(inducedFieldPoint.get_point());
    if (inducedFieldPoint.get_turn_index()) {
        result.set_turn_index(inducedFieldPoint.get_turn_index().value());
    }
    if (inducedFieldPoint.get_label()) {
        result.set_label(inducedFieldPoint.get_label().value());
    }
    
    return result;
}

void MagneticFieldStrengthAlbach2DModel::setupFromMagnetic(
    Magnetic magnetic, 
    const std::vector<Wire>& wirePerWinding
) {
    // Get turns description
    if (!magnetic.get_coil().get_turns_description()) {
        throw std::runtime_error("Missing turns description in coil");
    }
    auto turns = magnetic.get_coil().get_turns_description().value();
    
    // Set up all turns from the coil
    _turns.clear();
    for (size_t turnIdx = 0; turnIdx < turns.size(); ++turnIdx) {
        auto& turn = turns[turnIdx];
        AlbachTurnPosition albachTurn;
        
        // In 2D cross-section, x = radial, y = axial
        albachTurn.r = std::abs(turn.get_coordinates()[0]);
        albachTurn.z = turn.get_coordinates()[1];
        albachTurn.current = 1.0; // Will be scaled per harmonic
        albachTurn.turnIndex = turnIdx;

        // Get wire info for this turn to set dimensions for rectangular wires
        auto windingIndex = magnetic.get_mutable_coil().get_winding_index_by_name(turn.get_winding());
        if (windingIndex < wirePerWinding.size()) {
            auto& wire = wirePerWinding[windingIndex];
            if (wire.get_type() != WireType::ROUND && wire.get_type() != WireType::LITZ) {
                // Rectangular, foil, or planar wire - set dimensions for subdivision
                if (wire.get_conducting_width()) {
                    albachTurn.width = resolve_dimensional_values(wire.get_conducting_width().value());
                }
                if (wire.get_conducting_height()) {
                    albachTurn.height = resolve_dimensional_values(wire.get_conducting_height().value());
                }
            }
            // For round/litz wires, width and height stay at 0 (point filament)
        }
        _turns.push_back(albachTurn);
    }
}



// ============================================================================
// MagneticFieldStrengthSullivanModel Implementation
// (2D Image Method / Biot-Savart for gap fringing field)
// ============================================================================
//
// THEORY (from Sullivan's shapeopt MATLAB code):
// -------
// The air gap is modeled as a set of current filaments distributed along the
// gap length. For each filament at position R_gap:
//   - A "cross" current (+I_per_div, into page) is placed at the gap face
//   - A "dot" current (-I_per_div, out of page) is placed at the mirror
//     position (reflected about x=0 for center gaps)
//
// The winding window (width bw, height hw) is the fundamental unit cell.
// Image copies are tiled in both x and y:
//   x: at x_center + n * 2*hw,  n in [-imageUnitsX, +imageUnitsX]
//   y: at y_center + m * bw,    m in [-imageUnitsY, +imageUnitsY]
//
// Total field at point P is superposition of all image contributions:
//   B(P) = sum (mu_0*I)/(2*pi) * (P - R_fil) / |P - R_fil|^2
// Then H = B / mu_0
//
// A 0.9 attenuation factor is applied (same as Roshen) to account for
// the fraction of MMF that produces external fringing field.
//
// MAPPING FROM MATLAB CODE:
// -------------------------
// In the original shapeopt code (function Bfinite):
//   - pvec(1:2) = unit_of_X, unit_of_Y  -> _imageUnitsX, _imageUnitsY
//   - pvec(3:4) = bw, hw                -> estimated from gap geometry
//   - pvec(7:8) = gw, gap_div           -> gap.get_length(), _gapDivisions
//   - pvec(9)   = I_per_gap_div         -> I_total / _gapDivisions
//   - pvec(10)  = Rgbase(k)             -> filament position (complex)
//   - const1 = u0*(j)*I/(2*pi)          -> Biot-Savart coefficient
//   - R1_1/R1_2: cross/dot current pair
//   - center_matrix: image unit centers
//

ComplexFieldPoint MagneticFieldStrengthSullivanModel::get_magnetic_field_strength_between_gap_and_point(
    CoreGap gap, double magneticFieldStrengthGap, FieldPoint inducedFieldPoint) {

    if (!gap.get_section_dimensions()) {
        throw GapException("Gap is missing section dimensions");
    }
    if (!gap.get_coordinates()) {
        throw GapException("Gap is missing coordinates");
    }

    // ---- Extract gap geometry ----
    double gapLength = gap.get_length();
    double gapX = gap.get_coordinates().value()[0];
    double gapY = gap.get_coordinates().value()[1];
    double columnWidth = gap.get_section_dimensions().value()[0];

    // ---- Estimate winding window dimensions ----
    // bw: window breadth in y-direction (along the gap), approx = column width
    // hw: window height in x-direction (perpendicular to gap)
    // For center gap (gapX=0): hw ~ columnWidth (the window extends from
    //   the centerpost edge outward)
    // For lateral gap: hw ~ 2*|gapX|
    double bw = columnWidth;
    double hw;
    if (std::abs(gapX) > 1e-10) {
        hw = 2.0 * std::abs(gapX);
    } else {
        hw = columnWidth;
    }

    // ---- Compute total gap current (Ampere's law: NI = H_gap * gapLength) ----
    double I_total = magneticFieldStrengthGap * gapLength;
    double I_per_div = I_total / _gapDivisions;

    // ---- Empirical attenuation (consistent with Roshen) ----
    double attenuationFactor = 0.9;

    // ---- Gap filament spacing ----
    double gapGrid = gapLength / _gapDivisions;

    // ---- Point of interest ----
    double xP = inducedFieldPoint.get_point()[0];
    double yP = inducedFieldPoint.get_point()[1];

    // Accumulate B field components
    double Bx_total = 0.0;
    double By_total = 0.0;

    double u0 = Constants().vacuumPermeability;

    // ---- For each gap filament ----
    for (int gapIdx = 0; gapIdx < _gapDivisions; ++gapIdx) {
        // Y-position of this filament relative to gap center
        double filY;
        if (_gapDivisions == 1) {
            filY = 0.0;
        } else {
            filY = -(gapLength - gapGrid) / 2.0 + gapIdx * gapGrid;
        }

        // Absolute position of the "cross" current (into page). A lateral gap's sits at the leg; a
        // central gap's at the centre post's surface facing the +x window (x = +columnWidth/2): a gap
        // in a leg is the negative of the leg's magnetisation, i.e. opposite surface currents on its
        // two faces, and the post's +x face carries the same sign as a lateral leg's window face.
        double crossX, crossY;
        if (std::abs(gapX) < 1e-10) {
            crossX = columnWidth / 2;
            crossY = gapY + filY;
        } else {
            crossX = gapX;
            crossY = gapY + filY;
        }

        // Mirror image "dot" current (out of page), reflected about x=0: the other lateral leg, or
        // the centre post's -x face.
        double dotX = -crossX;
        double dotY = crossY;

        // ---- Sum over all image units ----
        // This is the core of the method of images from Sullivan's code:
        // center_matrix = ones(size(y_temp))' * x_temp + j*y_temp' * ones(size(x_temp))
        // where x_temp = 2*hw * linspace(-unit_of_X, unit_of_X, ...)
        //       y_temp = bw  * linspace(-unit_of_Y, unit_of_Y, ...)
        for (int nx = -_imageUnitsX; nx <= _imageUnitsX; ++nx) {
            for (int ny = -_imageUnitsY; ny <= _imageUnitsY; ++ny) {
                double unitCenterX = nx * 2.0 * hw;
                double unitCenterY = ny * bw;

                // "Cross" current position in this image unit
                double srcCrossX = crossX + unitCenterX;
                double srcCrossY = crossY + unitCenterY;

                // "Dot" current position in this image unit
                double srcDotX = dotX + unitCenterX;
                double srcDotY = dotY + unitCenterY;

                // Biot-Savart for "cross" current (INTO page, +z direction)
                // B_x = +(mu_0*I)/(2*pi) * dy/r^2
                // B_y = -(mu_0*I)/(2*pi) * dx/r^2
                {
                    double dx = xP - srcCrossX;
                    double dy = yP - srcCrossY;
                    double r2 = dx * dx + dy * dy;
                    // Avoid division by zero (same approach as MATLAB code:
                    // Rp_abs = ((Rp_abs == 0) + Rp_abs); )
                    if (r2 < 1e-30) r2 = 1.0;

                    double coeff = u0 * I_per_div / (2.0 * std::numbers::pi * r2);
                    Bx_total += coeff * dy;
                    By_total -= coeff * dx;
                }

                // Biot-Savart for "dot" current (OUT OF page, -z direction)
                // Opposite sign current
                {
                    double dx = xP - srcDotX;
                    double dy = yP - srcDotY;
                    double r2 = dx * dx + dy * dy;
                    if (r2 < 1e-30) r2 = 1.0;

                    double coeff = u0 * (-I_per_div) / (2.0 * std::numbers::pi * r2);
                    Bx_total += coeff * dy;
                    By_total -= coeff * dx;
                }
            }
        }
    }

    // Convert B to H: H = B / mu_0. SIGN (ABT #1463, see the Roshen model): the field must be that
    // of a positive magnetizing MMF, whose flux runs -y down a lateral leg. As summed above, the
    // lateral gap's "cross" (at the leg, x = gapX) and mirrored "dot" (x = -gapX) filaments both
    // give +y in the window between them for H_g > 0, the opposite; hence the minus. A central
    // gap's filaments sit on the post's two faces (they used to coincide at x = 0 and cancel, so a
    // central-leg gap had no field); the +x face carries the lateral leg's window-face sign.
    double Hx = -attenuationFactor * Bx_total / u0;
    double Hy = -attenuationFactor * By_total / u0;

    if (std::isnan(Hx) || std::isnan(Hy)) {
        throw NaNResultException("NaN found in Sullivan's fringing field model");
    }

    ComplexFieldPoint complexFieldPoint;
    complexFieldPoint.set_real(Hx);
    complexFieldPoint.set_imaginary(Hy);
    complexFieldPoint.set_point(inducedFieldPoint.get_point());
    if (inducedFieldPoint.get_turn_index()) {
        complexFieldPoint.set_turn_index(inducedFieldPoint.get_turn_index().value());
    }
    return complexFieldPoint;
}

// ============================================================================
// MagneticFieldStrengthImagedMmfSheetsModel (ABT #1409)
// ============================================================================

ComplexFieldPoint MagneticFieldStrengthImagedMmfSheetsModel::get_magnetic_field_strength_between_two_points(
    [[maybe_unused]] const FieldPoint& inducingFieldPoint,
    [[maybe_unused]] const FieldPoint& inducedFieldPoint,
    [[maybe_unused]] std::optional<size_t> inducingWireIndex) {
    throw CalculationException(ErrorCode::CALCULATION_ERROR,
        "IMAGED_MMF_SHEETS computes the window field of all turns and gaps together; it has no point-pair kernel");
}

// Uniform current `current` over [x1,x2] x [y1,y2], out of the plane. Exact 2D integral of the
// line-current field: with u = x - x', v = y - y' and P(u, v) = u ln(u^2 + v^2) + 2 v atan(u / v),
//   Hx = -J/(4 pi) [P]_{u,v},   Hy = J/(4 pi) [P(v, u)]_{u,v}   (double differences over both limits).
std::pair<double, double> MagneticFieldStrengthImagedMmfSheetsModel::rectangle_field(double x, double y, double x1, double x2, double y1, double y2, double current) {
    auto P = [](double u, double v) {
        double r2 = u * u + v * v;
        double logarithmicPart = r2 > 0 ? u * std::log(r2) : 0.0;
        double angularPart = v != 0 ? 2 * v * std::atan(u / v) : 0.0;
        return logarithmicPart + angularPart;
    };
    double density = current / ((x2 - x1) * (y2 - y1));
    double ua = x - x2, ub = x - x1, va = y - y2, vb = y - y1;
    double Hx = -density / (4 * std::numbers::pi) * (P(ub, vb) - P(ub, va) - P(ua, vb) + P(ua, va));
    double Hy = density / (4 * std::numbers::pi) * (P(vb, ub) - P(va, ub) - P(vb, ua) + P(va, ua));
    return {Hx, Hy};
}

// Uniform current `current` spread over the segment x = xs, y in [y1, y2].
std::pair<double, double> MagneticFieldStrengthImagedMmfSheetsModel::vertical_sheet_field(double x, double y, double xs, double y1, double y2, double current) {
    double u = x - xs;
    double va = y - y2, vb = y - y1;
    double linearDensity = current / (y2 - y1);
    double Hx = -linearDensity / (4 * std::numbers::pi) * (std::log(u * u + vb * vb) - std::log(u * u + va * va));
    double Hy;
    if (u != 0) {
        Hy = linearDensity / (2 * std::numbers::pi) * (std::atan(vb / u) - std::atan(va / u));
    }
    else if (va * vb > 0) {
        Hy = 0;
    }
    else {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "IMAGED_MMF_SHEETS: field requested on a gap sheet");
    }
    return {Hx, Hy};
}

std::pair<double, double> MagneticFieldStrengthImagedMmfSheetsModel::filament_field(double x, double y, double xs, double ys, double current) {
    double dx = x - xs, dy = y - ys;
    double r2 = dx * dx + dy * dy;
    if (r2 == 0) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "IMAGED_MMF_SHEETS: field requested on a filament");
    }
    return {-current * dy / (2 * std::numbers::pi * r2), current * dx / (2 * std::numbers::pi * r2)};
}

std::pair<double, double> MagneticFieldStrengthImagedMmfSheetsModel::source_field(const Source& source, double x, double y, double current) {
    if (source.x1 == source.x2 && source.y1 == source.y2) {
        return filament_field(x, y, source.x1, source.y1, current);
    }
    if (source.x1 == source.x2) {
        return vertical_sheet_field(x, y, source.x1, source.y1, source.y2, current);
    }
    return rectangle_field(x, y, source.x1, source.x2, source.y1, source.y2, current);
}

void MagneticFieldStrengthImagedMmfSheetsModel::setup(Magnetic magnetic, const std::vector<Wire>& wirePerWinding,
                                                      const std::vector<double>& currentDividerPerTurn,
                                                      const std::vector<int8_t>& currentDirectionPerWinding,
                                                      double frequency) {
    _turnSources.clear();
    _gapSources.clear();
    auto core = magnetic.get_core();
    if (core.get_shape_family() == CoreShapeFamily::T) {
        throw NotImplementedException("IMAGED_MMF_SHEETS: toroidal cores have no rectangular image frame");
    }
    if (!core.get_processed_description()) {
        throw CoreNotProcessedException("needed by the IMAGED_MMF_SHEETS field model");
    }
    auto windingWindows = core.get_processed_description()->get_winding_windows();
    if (windingWindows.size() != 1) {
        throw NotImplementedException("IMAGED_MMF_SHEETS: only single-window cores are supported (this core has " +
                                      std::to_string(windingWindows.size()) + " winding windows)");
    }
    if (!windingWindows[0].get_width() || !windingWindows[0].get_height()) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "IMAGED_MMF_SHEETS: the winding window has no width or height");
    }
    const double A = windingWindows[0].get_width().value();
    const double B = windingWindows[0].get_height().value();
    // Same frame as CoilMesherCenterModel for a single window: bounded left by the main column.
    const double frameLeftX = core.get_columns()[0].get_width() / 2;
    const double frameBottomY = -B / 2;

    int mirroringDimension = settings.get_magnetic_field_mirroring_dimension();
    if (mirroringDimension < 1) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "IMAGED_MMF_SHEETS needs the core walls (magnetic field mirroring dimension >= 1); without images the gap sheets are unbalanced");
    }
    bool completeCells = settings.get_magnetic_field_mirroring_complete_cells();
    double corePermeability = core.get_initial_permeability(defaults.ambientTemperature);
    int cellsX = mirroringDimension;
    int cellsY = mirroringDimension;
    if (completeCells) {
        cellsX = mirroringDimension * static_cast<int>(std::max(1.0, std::ceil(B / A)));
        cellsY = mirroringDimension * static_cast<int>(std::max(1.0, std::ceil(A / B)));
    }
    int mMinimum = completeCells ? -2 * cellsX - 1 : -cellsX;
    int mMaximum = completeCells ? 2 * cellsX : cellsX;
    int nMinimum = completeCells ? -2 * cellsY - 1 : -cellsY;
    int nMaximum = completeCells ? 2 * cellsY : cellsY;

    // The lattice rule and weights of CoilMesherCenterModel::generate_mesh_inducing_turn.
    auto appendImaged = [&](Source base, std::vector<Source>& out) {
        for (int m = mMinimum; m <= mMaximum; ++m) {
            for (int n = nMinimum; n <= nMaximum; ++n) {
                double multiplier = completeCells
                    ? std::pow((corePermeability - 1.0) / (corePermeability + 1.0), std::abs(m) + std::abs(n))
                    : (corePermeability - std::max(std::abs(m), std::abs(n))) / (corePermeability + std::max(std::abs(m), std::abs(n)));
                auto mapX = [&](double x) {
                    double a = x - frameLeftX;
                    return frameLeftX + ((m % 2 == 0) ? m * A + a : m * A + A - a);
                };
                auto mapY = [&](double y) {
                    double b = y - frameBottomY;
                    return frameBottomY + ((n % 2 == 0) ? n * B + b : n * B + B - b);
                };
                Source image = base;
                double xa = mapX(base.x1), xb = mapX(base.x2);
                double ya = mapY(base.y1), yb = mapY(base.y2);
                image.x1 = std::min(xa, xb);
                image.x2 = std::max(xa, xb);
                image.y1 = std::min(ya, yb);
                image.y2 = std::max(ya, yb);
                image.weight = base.weight * multiplier;
                image.isImage = (m != 0 || n != 0);
                out.push_back(image);
            }
        }
    };

    auto coil = magnetic.get_coil();
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("IMAGED_MMF_SHEETS: the coil has no turns description");
    }
    const auto turns = coil.get_turns_description().value();
    if (currentDividerPerTurn.size() != turns.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "IMAGED_MMF_SHEETS: " + std::to_string(currentDividerPerTurn.size()) +
                                    " current dividers for " + std::to_string(turns.size()) + " turns");
    }
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        const auto& turn = turns[turnIndex];
        if (turn.get_additional_coordinates()) {
            throw NotImplementedException("IMAGED_MMF_SHEETS: turns with a second crossing (multi-column windings) are not supported");
        }
        size_t windingIndex = coil.get_winding_index_by_name(turn.get_winding());
        auto wire = wirePerWinding.at(windingIndex);  // the dimension getters are non-const
        Source source;
        source.turnIndex = turnIndex;
        source.windingIndex = windingIndex;
        source.isImage = false;
        source.weight = currentDividerPerTurn[turnIndex] * currentDirectionPerWinding.at(windingIndex);
        double x = turn.get_coordinates()[0];
        double y = turn.get_coordinates()[1];
        if (wire.get_type() == WireType::ROUND || wire.get_type() == WireType::LITZ) {
            source.x1 = source.x2 = x;
            source.y1 = source.y2 = y;
        }
        else {
            double halfWidth = wire.get_maximum_conducting_width() / 2;
            double halfHeight = wire.get_maximum_conducting_height() / 2;
            source.x1 = x - halfWidth;
            source.x2 = x + halfWidth;
            source.y1 = y - halfHeight;
            source.y2 = y + halfHeight;
        }
        appendImaged(source, _turnSources);
    }

    // Gap sheets: MMF per ampere of magnetizing current.
    auto gapping = core.get_functional_description().get_gapping();
    bool anyFunctional = false;
    for (const auto& gap : gapping) {
        if (gap.get_type() == GapType::SUBTRACTIVE || gap.get_type() == GapType::ADDITIVE) {
            anyFunctional = true;
        }
    }
    if (!anyFunctional) {
        return;
    }
    auto reluctanceModel = ReluctanceModel::factory();
    InitialPermeability initialPermeabilityModel;
    double initialPermeability = initialPermeabilityModel.get_initial_permeability(core.resolve_material(), std::nullopt, std::nullopt, frequency);
    double totalReluctance = reluctanceModel->get_core_reluctance(core, initialPermeability).get_core_reluctance();
    double numberTurns = static_cast<double>(coil.get_functional_description()[0].get_number_turns());
    double fluxPerAmpere = numberTurns / totalReluctance;

    auto halfSectionOf = [](const CoreGap& gap) {
        if (!gap.get_section_dimensions() || !gap.get_coordinates()) {
            throw GapException("IMAGED_MMF_SHEETS: a gap has no section dimensions or coordinates");
        }
        return gap.get_section_dimensions().value()[0] / 2;
    };
    // ABT #1610: the gap model reports its storable energy at this core's Bsat (25 C reference: this
    // setup has no operating temperature); only the reluctance is read here.
    double magneticFluxDensitySaturation = core.get_magnetic_flux_density_saturation(true);
    std::map<long, double> lateralColumnReluctance;
    for (const auto& gap : gapping) {
        double x = gap.get_coordinates().value()[0];
        if (std::abs(x) >= halfSectionOf(gap)) {
            lateralColumnReluctance[std::lround(x * 1e6)] += reluctanceModel->get_gap_reluctance(gap, magneticFluxDensitySaturation).get_reluctance();
        }
    }
    double lateralConductance = 0;
    for (const auto& [column, reluctance] : lateralColumnReluctance) {
        lateralConductance += 1.0 / reluctance;
    }
    for (const auto& gap : gapping) {
        if (gap.get_type() != GapType::SUBTRACTIVE && gap.get_type() != GapType::ADDITIVE) {
            continue;  // residual mating surfaces carry no sheet (ABT #832)
        }
        double x = gap.get_coordinates().value()[0];
        if (x < 0) {
            continue;  // the other side's window
        }
        double halfSection = halfSectionOf(gap);
        double columnFluxPerAmpere = fluxPerAmpere;
        double sheetX;
        if (std::abs(x) < halfSection) {
            sheetX = x + halfSection;
        }
        else {
            columnFluxPerAmpere = fluxPerAmpere * (1.0 / lateralColumnReluctance.at(std::lround(x * 1e6))) / lateralConductance;
            sheetX = x - halfSection;
        }
        double mmfPerAmpere = columnFluxPerAmpere * reluctanceModel->get_gap_reluctance(gap, magneticFluxDensitySaturation).get_reluctance();
        double y = gap.get_coordinates().value()[1];
        Source sheet;
        sheet.x1 = sheet.x2 = sheetX;
        sheet.y1 = y - gap.get_length() / 2;
        sheet.y2 = y + gap.get_length() / 2;
        sheet.weight = -currentDirectionPerWinding.at(0) * mmfPerAmpere;
        sheet.windingIndex = 0;
        sheet.isImage = false;
        appendImaged(sheet, _gapSources);
    }
}

std::pair<double, double> MagneticFieldStrengthImagedMmfSheetsModel::turns_field(double x, double y, const std::vector<double>& currentPerWinding,
                                                                                 std::optional<size_t> excludedTurn, const std::vector<double>* multiplierPerTurn) const {
    double Hx = 0, Hy = 0;
    for (const auto& source : _turnSources) {
        if (!source.isImage && excludedTurn && source.turnIndex == excludedTurn) {
            continue;
        }
        double current = source.weight * currentPerWinding.at(source.windingIndex);
        if (multiplierPerTurn) {
            // ABT #1314: each strand's own share of its winding's current (a parallel split).
            current *= multiplierPerTurn->at(source.turnIndex.value());
        }
        if (current == 0) {
            continue;
        }
        auto [hx, hy] = source_field(source, x, y, current);
        Hx += hx;
        Hy += hy;
    }
    return {Hx, Hy};
}

std::pair<double, double> MagneticFieldStrengthImagedMmfSheetsModel::gaps_field(double x, double y) const {
    double Hx = 0, Hy = 0;
    for (const auto& source : _gapSources) {
        auto [hx, hy] = source_field(source, x, y, source.weight);
        Hx += hx;
        Hy += hy;
    }
    return {Hx, Hy};
}

// ---------------------------------------------------------------------------------------------------------------------
// ABT #1314: the physical current split between the parallels of a winding.
//
// The parallels of a winding are strands joined at both terminals: each sees the same voltage and their currents sum to
// the winding's. Strand s runs through the turns t of its parallel in series, so with the 2D extrusion the field model
// already uses (each turn crossing a straight conductor of the turn's length l_t),
//     V_s = sum_{t in s} [ R_t I_s + j w l_t d_t A_t ],   A_t = sum_{t'} d_{t'} I_{s(t')} (L'_{t t'} + W_t),
// d the winding's current direction in the section (the filament current is d times the MAS current), L'_{t t'} the 2D
// mutual inductance per unit length between the sections of crossings t and t' (source t' with its core images), and
// W_t the vector potential at t of the window-wall sources per ampere-turn of net MMF -- the MMF_BOUNDARY construction:
// the walls return the winding MMF, where it drops (gaps, ferrite), so every lattice cell is neutral and the lattice sum
// converges. Without them a truncated lattice of same-sign images leaves a spurious uniform field across the window that
// biases the split. With one turn this reduces to the per-turn system. Summing over the turns of each strand:
//     V_s = sum_{s'} Z_{s s'} I_{s'},   Z_{s s'} = delta_{s s'} R_s + j w sum_{t in s} l_t d_t sum_{t' in s'} d_{t'} (L'_{t t'} + W_t),
// R_s the strand's DC resistance (its turns plus its connection leads, exactly as WindingOhmicLosses charges it). The
// conductors carry uniform current density in this system: R is the DC resistance and L' includes the uniform-current
// internal inductance; each strand's own skin and proximity redistribution stay with the loss models. Per harmonic,
// [Z -E; E^T 0] [I; V] = [0; I_w] (E the strand-to-winding incidence) is one small dense complex solve.
//
// L'_{t t'} = -mu_0 / (2 pi) <ln |p - q|>, the mean over p in section t and q in section t' (images weighted by the
// mesher's image factor), all closed form: rectangle-rectangle (the fourth antiderivative of ln r, Hoer & Love's
// rectangle GMD), rectangle-sheet, point-rectangle and point-sheet antiderivatives; a round conductor carries uniform
// current, so outside itself it acts as its centre filament and its self term is ln r - 1/4. Pairs further apart than 8x
// their summed half-diagonals take the 4th-order multipole of the same means (remainder below 1e-6 of ln).
namespace {

// d2/du2 d2/dv2 = ln sqrt(u^2 + v^2).
double split_antiderivative_rectangle(double u, double v) {
    const double u2 = u * u;
    const double v2 = v * v;
    const double r2 = u2 + v2;
    if (r2 == 0) {
        return 0;
    }
    double value = (u2 * v2 / 4 - u2 * u2 / 24 - v2 * v2 / 24) * std::log(r2) - 25.0 / 24 * u2 * v2;
    if (u != 0) {
        value += u2 * u * v / 3 * std::atan(v / u);
    }
    if (v != 0) {
        value += u * v2 * v / 3 * std::atan(u / v);
    }
    return value / 2;
}

// d/du d2/dv2 = ln sqrt(u^2 + v^2) (u normal to the sheet, v along it).
double split_antiderivative_sheet(double u, double v) {
    const double u2 = u * u;
    const double v2 = v * v;
    const double r2 = u2 + v2;
    if (r2 == 0) {
        return 0;
    }
    const double logarithm = std::log(r2);
    double value = -u2 * u * logarithm / 12 - u2 * u / 24 + u * v2 * logarithm / 4 - 11 * u * v2 / 12;
    if (u != 0) {
        value += u2 * v / 2 * std::atan(v / u);
    }
    if (v != 0) {
        value += v2 * v / 6 * std::atan(u / v);
    }
    return value;
}

// d/du d/dv = ln sqrt(u^2 + v^2).
double split_antiderivative_point_rectangle(double u, double v) {
    const double r2 = u * u + v * v;
    if (r2 == 0) {
        return 0;
    }
    double value = u * v * std::log(r2) - 3 * u * v;
    if (u != 0) {
        value += u * u * std::atan(v / u);
    }
    if (v != 0) {
        value += v * v * std::atan(u / v);
    }
    return value / 2;
}

// d/dv = ln sqrt(u^2 + v^2).
double split_antiderivative_point_sheet(double u, double v) {
    const double r2 = u * u + v * v;
    if (r2 == 0) {
        return 0;
    }
    double value = v * std::log(r2) / 2 - v;
    if (u != 0) {
        value += u * std::atan(v / u);
    }
    return value;
}

// A conductor section or a wall sheet: centred at (x, y); a rectangle of half sizes (halfWidth, halfHeight), a sheet when
// one of them is 0, or a round section of radius `radius` (halfWidth = halfHeight = 0). A rectangle's half sizes are
// along its own axes, the window frame's turned by `angle` (radians; a toroid's radial bar). An image of a toroid's
// crossing acts in one region of the ring only (`region`, see CoilMesherCenterModel's toroid construction).
struct SplitSection {
    double x = 0;
    double y = 0;
    double halfWidth = 0;
    double halfHeight = 0;
    double radius = 0;
    bool round = false;
    double angle = 0;
    ToroidRegion region = ToroidRegion::EVERYWHERE;
    std::optional<size_t> window = std::nullopt;  // on a multi-window core, the window it acts in (ABT #2267)
    double reach() const { return round ? radius : std::sqrt(halfWidth * halfWidth + halfHeight * halfHeight); }
    // Second and fourth complex moments of the uniform section about its centre, <(x + j y)^k>.
    double moment2() const { return round ? 0.0 : (halfWidth * halfWidth - halfHeight * halfHeight) / 3; }
    double moment4() const {
        if (round) {
            return 0.0;
        }
        const double a2 = halfWidth * halfWidth;
        const double b2 = halfHeight * halfHeight;
        return a2 * a2 / 5 - 2 * a2 * b2 / 3 + b2 * b2 / 5;
    }
};

// The even complex moments <(x + j y)^k>, k = 0, 2, ..., 2 (splitSeriesMoments - 1), of a uniform axis-aligned section
// about its centre (a disk's vanish past k = 0). With <x^n> = a^n / (n + 1) over [-a, a] (n even):
// <(x + j y)^k> = sum over even i of C(k, i) (-1)^(i / 2) <x^(k - i)> <y^i>.
constexpr size_t splitSeriesMoments = 9;  // k up to 16
// C(2 index, 2 q), and 1 / (2 q + 1).
constexpr auto splitSeriesBinomials = [] {
    std::array<std::array<double, splitSeriesMoments>, splitSeriesMoments> binomials{};
    for (size_t index = 0; index < splitSeriesMoments; ++index) {
        double binomial = 1;  // C(k, j), j = 0 .. k
        const size_t k = 2 * index;
        for (size_t j = 0; j <= k; ++j) {
            if (j > 0) {
                binomial = binomial * static_cast<double>(k - j + 1) / static_cast<double>(j);
            }
            if (j % 2 == 0) {
                binomials[index][j / 2] = binomial;
            }
        }
    }
    return binomials;
}();
constexpr auto splitSeriesOddReciprocals = [] {
    std::array<double, splitSeriesMoments> reciprocals{};
    for (size_t q = 0; q < splitSeriesMoments; ++q) {
        reciprocals[q] = 1.0 / static_cast<double>(2 * q + 1);
    }
    return reciprocals;
}();
constexpr auto splitSeriesHalfReciprocals = [] {  // 1 / (2 index)
    std::array<double, splitSeriesMoments> reciprocals{};
    for (size_t index = 1; index < splitSeriesMoments; ++index) {
        reciprocals[index] = 1.0 / static_cast<double>(2 * index);
    }
    return reciprocals;
}();
std::array<double, splitSeriesMoments> split_even_moments_of(const SplitSection& section);
// The moments depend on the half sizes alone, and a winding's sections repeat a few sizes: the last ones are kept per thread.
std::array<double, splitSeriesMoments> split_even_moments(const SplitSection& section) {
    if (section.round) {
        std::array<double, splitSeriesMoments> moments{};
        moments[0] = 1;
        return moments;
    }
    struct Entry {
        double halfWidth = -1;
        double halfHeight = -1;
        std::array<double, splitSeriesMoments> moments{};
    };
    constexpr size_t slots = 64;
    thread_local std::array<Entry, slots> cache;
    uint64_t widthBits, heightBits;
    std::memcpy(&widthBits, &section.halfWidth, sizeof widthBits);
    std::memcpy(&heightBits, &section.halfHeight, sizeof heightBits);
    const uint64_t mixed = (widthBits ^ (heightBits * 0x9e3779b97f4a7c15ULL)) * 0xff51afd7ed558ccdULL;
    Entry& entry = cache[(mixed >> 58) % slots];
    if (std::memcmp(&entry.halfWidth, &section.halfWidth, sizeof(double)) != 0 || std::memcmp(&entry.halfHeight, &section.halfHeight, sizeof(double)) != 0) {
        entry.halfWidth = section.halfWidth;
        entry.halfHeight = section.halfHeight;
        entry.moments = split_even_moments_of(section);
    }
    return entry.moments;
}
std::array<double, splitSeriesMoments> split_even_moments_of(const SplitSection& section) {
    std::array<double, splitSeriesMoments> moments{};
    moments[0] = 1;
    std::array<double, splitSeriesMoments> meanPowerX{};  // <x^(2q)>
    std::array<double, splitSeriesMoments> meanPowerY{};  // <y^(2q)>
    double powerX = 1;
    double powerY = 1;
    const double squaredX = section.halfWidth * section.halfWidth;
    const double squaredY = section.halfHeight * section.halfHeight;
    for (size_t q = 0; q < splitSeriesMoments; ++q) {
        meanPowerX[q] = powerX * splitSeriesOddReciprocals[q];
        meanPowerY[q] = (q % 2 == 0 ? powerY : -powerY) * splitSeriesOddReciprocals[q];  // with (-1)^q: (j y)^(2q)
        powerX *= squaredX;
        powerY *= squaredY;
    }
    for (size_t index = 1; index < splitSeriesMoments; ++index) {
        double moment = 0;
        for (size_t q = 0; q <= index; ++q) {
            moment += splitSeriesBinomials[index][q] * meanPowerX[index - q] * meanPowerY[q];
        }
        moments[index] = moment;
    }
    return moments;
}

// The mean of ln |p - q| over two axis-aligned sections whose centres are (dx, dy) apart, more than twice their summed
// half-diagonals rho: ln |D + e| = ln |D| + Re sum (-1)^(k + 1) e^k / (k D^k), e = (p - c_target) - (q - c_source), whose odd
// moments vanish, to k = 16. The remainder is below (rho / |D|)^18 / (18 (1 - (rho / |D|)^2)) <= 2.8e-7 of ln (the 4th-order
// series it replaces beyond 8 rho stops at 6.5e-7); against the exact 16-corner form, 4e-9 at worst on 2e5 random pairs
// at 2 to 8 rho, the exact form's own rounding.
double split_log_series_sum(double dx, double dy, const SplitSection& target, const SplitSection& source) {
    const auto targetMoments = split_even_moments(target);
    const auto sourceMoments = split_even_moments(source);
    // 1 / D^2, D = dx + j dy.
    const std::complex<double> inverseSquared = 1.0 / std::complex<double>(dx * dx - dy * dy, 2 * dx * dy);
    std::complex<double> power = inverseSquared;
    double sum = 0;
    for (size_t index = 1; index < splitSeriesMoments; ++index) {
        // <e^k> = sum over even i of C(k, i) <target^i> <source^(k - i)>.
        double moment = 0;
        for (size_t q = 0; q <= index; ++q) {
            moment += splitSeriesBinomials[index][q] * targetMoments[q] * sourceMoments[index - q];
        }
        sum += moment * power.real() * splitSeriesHalfReciprocals[index];
        power *= inverseSquared;
    }
    return sum;
}
double split_mean_log_series(double dx, double dy, double d2, const SplitSection& target, const SplitSection& source) {
    return 0.5 * std::log(d2) - split_log_series_sum(dx, dy, target, source);
}

// The four corner differences of the ranges [p0, p1] and [q0, q1], with their signs in the double integral.
std::array<std::pair<double, double>, 4> split_corners(double p0, double p1, double q0, double q1) {
    return {{{p1 - q0, 1.0}, {p1 - q1, -1.0}, {p0 - q0, -1.0}, {p0 - q1, 1.0}}};
}

// Mean of ln sqrt((x - xs)^2 + (y - ys)^2) over the point (x, y) and the source section (rectangle or sheet).
double split_mean_log_point(double x, double y, const SplitSection& source) {
    if (source.round) {
        return 0.5 * std::log((x - source.x) * (x - source.x) + (y - source.y) * (y - source.y));
    }
    const double x0 = source.x - source.halfWidth, x1 = source.x + source.halfWidth;
    const double y0 = source.y - source.halfHeight, y1 = source.y + source.halfHeight;
    if (source.halfWidth == 0) {
        return (split_antiderivative_point_sheet(x - source.x, y - y0) - split_antiderivative_point_sheet(x - source.x, y - y1)) / (y1 - y0);
    }
    if (source.halfHeight == 0) {
        return (split_antiderivative_point_sheet(y - source.y, x - x0) - split_antiderivative_point_sheet(y - source.y, x - x1)) / (x1 - x0);
    }
    return (split_antiderivative_point_rectangle(x - x0, y - y0) - split_antiderivative_point_rectangle(x - x1, y - y0) -
            split_antiderivative_point_rectangle(x - x0, y - y1) + split_antiderivative_point_rectangle(x - x1, y - y1)) /
           ((x1 - x0) * (y1 - y0));
}

// Mean of ln |p - q| over p uniform in a disk of radius a and q uniform in a disk of radius b, centres d apart, when the
// disks overlap (d < a + b). The potential of disk b at p is ln rho (rho = |p - c_b|) outside it and
// ln b + (rho^2 - b^2) / (2 b^2) inside, so the mean is the mean over disk a of ln |p - c_b| plus the mean of
// g(rho) = ln(b / rho) + (rho^2 - b^2) / (2 b^2) over the lens. Circles about c_b lie wholly inside disk a for
// rho < a - d (closed form) and cross its edge for |d - a| < rho < d + a (arc 2 rho acos(.), Gauss-Legendre).
double split_mean_log_overlapping_disks(double a, double b, double d) {
    // Mean over disk a of ln |p - c_b|: ln d when c_b is outside it, ln a - (a^2 - d^2) / (2 a^2) inside.
    double mean = d >= a ? std::log(d) : std::log(a) - (a * a - d * d) / (2 * a * a);
    double lens = 0;  // integral of g over the lens
    const double inner = std::min(std::max(a - d, 0.0), b);
    if (inner > 0) {
        lens += std::numbers::pi * (inner * inner * std::log(b / inner) + inner * inner * inner * inner / (4 * b * b));
    }
    const double lower = std::max(std::abs(d - a), inner);
    const double upper = std::min(b, d + a);
    if (upper > lower && d > 0) {
        static const auto gaussLegendre = [] {
            constexpr size_t order = 48;
            std::array<std::pair<double, double>, order> nodes{};
            for (size_t i = 0; i < order; ++i) {
                double x = std::cos(std::numbers::pi * (i + 0.75) / (order + 0.5));
                double derivative = 0;
                for (int iteration = 0; iteration < 100; ++iteration) {
                    double p0 = 1, p1 = x;
                    for (size_t k = 2; k <= order; ++k) {
                        double p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k;
                        p0 = p1;
                        p1 = p2;
                    }
                    derivative = order * (x * p1 - p0) / (x * x - 1);
                    double step = p1 / derivative;
                    x -= step;
                    if (std::abs(step) < 1e-16) {
                        break;
                    }
                }
                nodes[i] = {x, 2 / ((1 - x * x) * derivative * derivative)};
            }
            return nodes;
        }();
        const double half = (upper - lower) / 2, middle = (upper + lower) / 2;
        for (const auto& [node, weight] : gaussLegendre) {
            const double rho = middle + half * node;
            const double cosine = std::clamp((d * d + rho * rho - a * a) / (2 * d * rho), -1.0, 1.0);
            const double g = std::log(b / rho) + (rho * rho - b * b) / (2 * b * b);
            lens += half * weight * g * 2 * rho * std::acos(cosine);
        }
    }
    return mean + lens / (std::numbers::pi * a * a);
}

// Mean of ln |p - q| over p in the target conductor section and q in the source section, both axis-aligned.
double split_mean_log_aligned(const SplitSection& target, const SplitSection& source) {
    const double dx = target.x - source.x;
    const double dy = target.y - source.y;
    const double d2 = dx * dx + dy * dy;
    const double reach = target.reach() + source.reach();
    if (d2 > 64 * reach * reach) {
        const double inverse4 = 1.0 / (d2 * d2);
        const double real2 = (dx * dx - dy * dy) * inverse4;
        const double real4 = (dx * dx * dx * dx - 6 * dx * dx * dy * dy + dy * dy * dy * dy) * inverse4 * inverse4;
        const double m2 = target.moment2() + source.moment2();
        const double m4 = target.moment4() + 6 * target.moment2() * source.moment2() + source.moment4();
        return 0.5 * std::log(d2) - m2 * real2 / 2 - m4 * real4 / 4;
    }
    if (d2 > 4 * reach * reach && !(target.round && source.round)) {
        return split_mean_log_series(dx, dy, d2, target, source);
    }
    if (target.round && source.round) {
        // Distinct uniform disks act on each other as their centre filaments when they do not overlap. A crossing and its
        // own (m = 0) image coincide, and touching bundles overlap by the rounding of their coordinates: those take the
        // exact overlapping-disk mean (ABT #1314; an exact d2 == 0 test missed the self term and read ln(1e-18)).
        const double contact = target.radius + source.radius;
        if (d2 >= contact * contact) {
            return 0.5 * std::log(d2);
        }
        return split_mean_log_overlapping_disks(target.radius, source.radius, std::sqrt(d2));
    }
    if (target.round) {
        // Mean over the disk of the source's potential = its value at the centre (harmonic outside the source).
        return split_mean_log_point(target.x, target.y, source);
    }
    const double x0 = target.x - target.halfWidth, x1 = target.x + target.halfWidth;
    const double y0 = target.y - target.halfHeight, y1 = target.y + target.halfHeight;
    const double area = (x1 - x0) * (y1 - y0);
    if (!(area > 0)) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Parallel current split: a conductor section has no area");
    }
    if (source.round) {
        // The disk is its centre filament outside itself: the mean over the rectangle of ln |p - c|.
        SplitSection centre;
        centre.x = target.x;
        centre.y = target.y;
        centre.halfWidth = target.halfWidth;
        centre.halfHeight = target.halfHeight;
        return split_mean_log_point(source.x, source.y, centre);
    }
    const double sx0 = source.x - source.halfWidth, sx1 = source.x + source.halfWidth;
    const double sy0 = source.y - source.halfHeight, sy1 = source.y + source.halfHeight;
    double sum = 0;
    if (source.halfWidth == 0) {
        for (const auto& [v, signV] : split_corners(sy0, sy1, y0, y1)) {
            sum += signV * (split_antiderivative_sheet(source.x - x0, v) - split_antiderivative_sheet(source.x - x1, v));
        }
        return sum / ((sy1 - sy0) * area);
    }
    if (source.halfHeight == 0) {
        for (const auto& [u, signU] : split_corners(sx0, sx1, x0, x1)) {
            sum += signU * (split_antiderivative_sheet(source.y - y0, u) - split_antiderivative_sheet(source.y - y1, u));
        }
        return sum / ((sx1 - sx0) * area);
    }
    for (const auto& [u, signU] : split_corners(sx0, sx1, x0, x1)) {
        for (const auto& [v, signV] : split_corners(sy0, sy1, y0, y1)) {
            sum += signU * signV * split_antiderivative_rectangle(u, v);
        }
    }
    return sum / ((sx1 - sx0) * (sy1 - sy0) * area);
}

// ln |D| less the mean of ln |p - q| over two axis-aligned sections (D the difference of their centres), where
// split_mean_log_aligned takes a far series (it is that series without its ln |D|); nullopt where it takes an exact form.
std::optional<double> split_log_excess_far(const SplitSection& target, const SplitSection& source) {
    const double dx = target.x - source.x;
    const double dy = target.y - source.y;
    const double d2 = dx * dx + dy * dy;
    const double reach = target.reach() + source.reach();
    if (d2 > 64 * reach * reach) {
        const double inverse4 = 1.0 / (d2 * d2);
        const double real2 = (dx * dx - dy * dy) * inverse4;
        const double real4 = (dx * dx * dx * dx - 6 * dx * dx * dy * dy + dy * dy * dy * dy) * inverse4 * inverse4;
        const double m2 = target.moment2() + source.moment2();
        const double m4 = target.moment4() + 6 * target.moment2() * source.moment2() + source.moment4();
        return m2 * real2 / 2 + m4 * real4 / 4;
    }
    if (d2 > 4 * reach * reach && !(target.round && source.round)) {
        return split_log_series_sum(dx, dy, target, source);
    }
    return std::nullopt;
}

// The split's conductor mean-log memo (ABT #2528): the first value kept for a relative geometry, by its key rounded to a
// picometre (see conductor_mean_log). Open addressing with the keys inline: a lookup reads one array, where a node map
// read a bucket and then a node (ABT #3691: the node map was a fifth of a flat-turn split's operator build). A key gives
// what the map gave: the first value stored for it, never replaced.
class ConductorMeanLogMemo {
  public:
    static constexpr size_t keyLength = 6;  // x and y offsets, the target's half width and height, the image's
    ConductorMeanLogMemo() { allocate(initialSlots); }
    ~ConductorMeanLogMemo() { std::free(_slots); }
    ConductorMeanLogMemo(const ConductorMeanLogMemo&) = delete;
    ConductorMeanLogMemo& operator=(const ConductorMeanLogMemo&) = delete;
    // The value stored for `key`, or none.
    const double* find(const int64_t* key) const {
        const uint64_t sizes = sizes_of(key);
        if (sizes == 0) {
            return nullptr;  // a size never stored: neither is the key
        }
        for (size_t slot = first_slot(key[0], key[1], sizes);; slot = (slot + 1) & _mask) {
            const Slot& candidate = _slots[slot];
            if (candidate.sizes == 0) {
                return nullptr;
            }
            if (candidate.sizes == sizes && candidate.x == key[0] && candidate.y == key[1]) {
                return &candidate.value;
            }
        }
    }
    // Stores `value` for `key` unless it holds one already.
    void emplace(const int64_t* key, double value) {
        if (2 * (_count + 1) > _mask + 1) {
            grow();
        }
        insert(key[0], key[1], intern(key), value);
    }

  private:
    // A key in 32 bytes: the four sizes are numbered as first seen (a split has a few cell sizes), so equal keys, and only
    // they, have equal slots. sizes 0: an empty slot.
    struct Slot {
        int64_t x;
        int64_t y;
        uint64_t sizes;  // (target size number + 1) << 32 | (image size number + 1)
        double value;
    };
    static constexpr size_t initialSlots = size_t(1) << 12;
    static constexpr size_t hugePage = size_t(1) << 21;
    // The number of a (half width, half height), or -1 when never numbered.
    int64_t number_of(int64_t halfWidth, int64_t halfHeight) const {
        for (size_t index = 0; index < _sizes.size(); ++index) {
            if (_sizes[index][0] == halfWidth && _sizes[index][1] == halfHeight) {
                return static_cast<int64_t>(index);
            }
        }
        return -1;
    }
    uint64_t sizes_of(const int64_t* key) const {
        const int64_t target = number_of(key[2], key[3]);
        const int64_t image = number_of(key[4], key[5]);
        if (target < 0 || image < 0) {
            return 0;
        }
        return (static_cast<uint64_t>(target + 1) << 32) | static_cast<uint64_t>(image + 1);
    }
    uint64_t intern(const int64_t* key) {
        for (size_t side = 0; side < 2; ++side) {
            if (number_of(key[2 + 2 * side], key[3 + 2 * side]) < 0) {
                if (_sizes.size() >= 0xffffffffu) {
                    throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Parallel current split: too many conductor sizes for the mean-log memo");
                }
                _sizes.push_back({key[2 + 2 * side], key[3 + 2 * side]});
            }
        }
        return sizes_of(key);
    }
    size_t first_slot(int64_t x, int64_t y, uint64_t sizes) const {
        uint64_t hash = 1469598103934665603ULL;
        for (uint64_t word : {static_cast<uint64_t>(x), static_cast<uint64_t>(y), sizes}) {
            hash ^= word;
            hash *= 1099511628211ULL;
        }
        hash ^= hash >> 32;
        hash *= 0xbf58476d1ce4e5b9ULL;
        hash ^= hash >> 29;
        return static_cast<size_t>(hash) & _mask;
    }
    void insert(int64_t x, int64_t y, uint64_t sizes, double value) {
        for (size_t slot = first_slot(x, y, sizes);; slot = (slot + 1) & _mask) {
            Slot& candidate = _slots[slot];
            if (candidate.sizes == 0) {
                candidate = {x, y, sizes, value};
                ++_count;
                return;
            }
            if (candidate.sizes == sizes && candidate.x == x && candidate.y == y) {
                return;
            }
        }
    }
    // Zeroed slots; a large table on huge pages where the system has them (its lookups land anywhere in it).
    void allocate(size_t slots) {
        const size_t bytes = slots * sizeof(Slot);
        void* memory = nullptr;
#if defined(__linux__) && !defined(__EMSCRIPTEN__)
        if (bytes >= hugePage) {
            memory = std::aligned_alloc(hugePage, bytes);
            if (memory) {
                madvise(memory, bytes, MADV_HUGEPAGE);
            }
        }
#endif
        if (!memory) {
            memory = std::malloc(bytes);
        }
        if (!memory) {
            throw std::bad_alloc();
        }
        std::memset(memory, 0, bytes);
        _slots = static_cast<Slot*>(memory);
        _mask = slots - 1;
        _count = 0;
    }
    void grow() {
        Slot* previous = _slots;
        const size_t previousSlots = _mask + 1;
        allocate(2 * previousSlots);
        for (size_t slot = 0; slot < previousSlots; ++slot) {
            if (previous[slot].sizes != 0) {
                insert(previous[slot].x, previous[slot].y, previous[slot].sizes, previous[slot].value);
            }
        }
        std::free(previous);
    }
    std::vector<std::array<int64_t, 2>> _sizes;
    Slot* _slots = nullptr;
    size_t _mask = 0;
    size_t _count = 0;
};

// cos and sin of an angle, as std::cos and std::sin give them: the sections of a split repeat a few angles (a toroid's
// turns), so the last ones are kept per thread, keyed by the angle's bits.
std::pair<double, double> split_cosine_sine(double angle) {
    struct Entry {
        uint64_t bits = ~uint64_t(0);
        double cosine = 0;
        double sine = 0;
    };
    constexpr size_t slots = 128;
    thread_local std::array<Entry, slots> cache;
    uint64_t bits;
    std::memcpy(&bits, &angle, sizeof bits);
    Entry& entry = cache[((bits * 0x9e3779b97f4a7c15ULL) >> 57) % slots];
    if (entry.bits != bits) {
        entry.cosine = std::cos(angle);
        entry.sine = std::sin(angle);
        entry.bits = bits;
    }
    return {entry.cosine, entry.sine};
}

// The section seen in a frame turned by `angle`: its centre's coordinates there, and its own angle less `angle`.
SplitSection split_in_frame(const SplitSection& section, double angle) {
    SplitSection turned = section;
    const auto [cosine, sine] = split_cosine_sine(angle);
    turned.x = section.x * cosine + section.y * sine;
    turned.y = -section.x * sine + section.y * cosine;
    turned.angle = section.angle - angle;
    return turned;
}

// Mean of ln |p - q| over two non-parallel rectangles near each other (neighbouring radial bars, split_mean_log): the
// source's exact potential in its own frame, averaged over the target by Gauss-Legendre on pieces of it no larger than
// their distance from the source.
double split_mean_log_turned_near(const SplitSection& target, const SplitSection& source) {
    static constexpr std::array<double, 8> nodes{-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                                                  0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
    static constexpr std::array<double, 8> weights{0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                                                    0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
    const double dx = target.x - source.x;
    const double dy = target.y - source.y;
    const double d2 = dx * dx + dy * dy;
    const double reach = target.reach() + source.reach();
    const double separation = std::max(std::sqrt(d2) - reach, 0.0);
    const double targetReach = target.reach();
    const size_t pieces = separation >= targetReach ? 1 : static_cast<size_t>(std::ceil(std::min(4.0, targetReach / std::max(separation, targetReach / 4))));
    const auto [cosine, sine] = split_cosine_sine(target.angle);
    const auto [sourceCosine, sourceSine] = split_cosine_sine(source.angle);
    SplitSection centredSource = source;
    centredSource.x = 0;
    centredSource.y = 0;
    centredSource.angle = 0;
    double mean = 0;
    for (size_t pieceU = 0; pieceU < pieces; ++pieceU) {
        for (size_t pieceV = 0; pieceV < pieces; ++pieceV) {
            for (size_t i = 0; i < nodes.size(); ++i) {
                const double u = target.halfWidth * ((2.0 * pieceU + 1 + nodes[i]) / pieces - 1);
                for (size_t j = 0; j < nodes.size(); ++j) {
                    const double v = target.halfHeight * ((2.0 * pieceV + 1 + nodes[j]) / pieces - 1);
                    const double pointX = target.x + u * cosine - v * sine - source.x;
                    const double pointY = target.y + u * sine + v * cosine - source.y;
                    mean += weights[i] * weights[j] * split_mean_log_point(pointX * sourceCosine + pointY * sourceSine, -pointX * sourceSine + pointY * sourceCosine, centredSource);
                }
            }
        }
    }
    return mean / (4.0 * static_cast<double>(pieces * pieces));
}

// The near non-parallel pairs of a toroid repeat from turn to turn, each a rotation of the others (ABT #2594, Alf
// 2026-11-29: values may move 4e-11 per turn and harmonic). The mean log does not change when both sections turn
// together, so each pair is evaluated in its target's frame: the target at the origin along its axes, the source where it
// lies from there, both read back from the pair's key, the frame coordinates rounded to a femtometre and the angle between
// them to 1e-14 rad. The value is a function of the key alone (whichever pair, thread or order evaluates it), and is kept
// per thread.
double split_mean_log_turned_near_in_frame(const SplitSection& target, const SplitSection& source) {
    struct Key {
        int64_t v[7];
        bool operator==(const Key& other) const { return std::equal(std::begin(v), std::end(v), std::begin(other.v)); }
    };
    struct KeyHash {
        size_t operator()(const Key& key) const {
            uint64_t hash = 1469598103934665603ULL;
            for (auto value : key.v) {
                hash ^= static_cast<uint64_t>(value);
                hash *= 1099511628211ULL;
            }
            return static_cast<size_t>(hash ^ (hash >> 29));
        }
    };
    constexpr double lengthQuantum = 1e-15;
    constexpr double angleQuantum = 1e-14;
    constexpr size_t maximumKept = 1 << 21;
    thread_local std::unordered_map<Key, double, KeyHash> kept;
    const auto [cosine, sine] = split_cosine_sine(target.angle);
    const double dx = source.x - target.x;
    const double dy = source.y - target.y;
    auto length_of = [](double value) { return static_cast<int64_t>(std::llround(value / lengthQuantum)); };
    const Key key{{length_of(dx * cosine + dy * sine), length_of(-dx * sine + dy * cosine),
                   static_cast<int64_t>(std::llround(std::remainder(source.angle - target.angle, 2 * std::numbers::pi) / angleQuantum)),
                   length_of(target.halfWidth), length_of(target.halfHeight), length_of(source.halfWidth), length_of(source.halfHeight)}};
    if (auto found = kept.find(key); found != kept.end()) {
        return found->second;
    }
    SplitSection canonicalTarget;
    canonicalTarget.halfWidth = static_cast<double>(key.v[3]) * lengthQuantum;
    canonicalTarget.halfHeight = static_cast<double>(key.v[4]) * lengthQuantum;
    SplitSection canonicalSource;
    canonicalSource.x = static_cast<double>(key.v[0]) * lengthQuantum;
    canonicalSource.y = static_cast<double>(key.v[1]) * lengthQuantum;
    canonicalSource.angle = static_cast<double>(key.v[2]) * angleQuantum;
    canonicalSource.halfWidth = static_cast<double>(key.v[5]) * lengthQuantum;
    canonicalSource.halfHeight = static_cast<double>(key.v[6]) * lengthQuantum;
    const double value = split_mean_log_turned_near(canonicalTarget, canonicalSource);
    if (kept.size() >= maximumKept) {
        kept.clear();  // only what is kept, never a value, depends on it
    }
    kept.emplace(key, value);
    return value;
}

// Mean of ln |p - q| over p in the target conductor section and q in the source section.
double split_mean_log(const SplitSection& target, const SplitSection& source) {
    // A round section has no axes: it takes the other's.
    const double targetAngle = target.round ? source.angle : target.angle;
    const double sourceAngle = source.round ? target.angle : source.angle;
    if (targetAngle == 0 && sourceAngle == 0) {
        return split_mean_log_aligned(target, source);
    }
    if (std::abs(targetAngle - sourceAngle) < 1e-12) {
        // Parallel sections (a conductor's own cells, its images): exact in their common frame.
        auto alignedTarget = split_in_frame(target, targetAngle);
        auto alignedSource = split_in_frame(source, targetAngle);
        alignedTarget.angle = 0;
        alignedSource.angle = 0;
        return split_mean_log_aligned(alignedTarget, alignedSource);
    }
    const double dx = target.x - source.x;
    const double dy = target.y - source.y;
    const double d2 = dx * dx + dy * dy;
    const double reach = target.reach() + source.reach();
    if (d2 > 64 * reach * reach) {
        // The far series of split_mean_log_aligned with each section's complex moments turned by its angle.
        const std::complex<double> inverse = 1.0 / std::complex<double>(dx, dy);
        const std::complex<double> inverse2 = inverse * inverse;
        const auto [targetTurnCosine, targetTurnSine] = split_cosine_sine(2 * targetAngle);
        const auto [sourceTurnCosine, sourceTurnSine] = split_cosine_sine(2 * sourceAngle);
        const std::complex<double> targetTurn(targetTurnCosine, targetTurnSine);  // std::polar(1, 2 targetAngle)
        const std::complex<double> sourceTurn(sourceTurnCosine, sourceTurnSine);
        const std::complex<double> m2 = target.moment2() * targetTurn + source.moment2() * sourceTurn;
        const std::complex<double> m4 = target.moment4() * targetTurn * targetTurn + 6.0 * target.moment2() * source.moment2() * targetTurn * sourceTurn +
                                        source.moment4() * sourceTurn * sourceTurn;
        return 0.5 * std::log(d2) - std::real(m2 * inverse2) / 2 - std::real(m4 * inverse2 * inverse2) / 4;
    }
    // Non-parallel rectangles near each other (neighbouring radial bars): split_mean_log_turned_near, in the target's frame.
    if (target.round) {
        // Harmonic outside the source: the mean over the disk is the value at its centre.
        const auto local = split_in_frame(target, source.angle);
        auto aligned = split_in_frame(source, source.angle);
        return split_mean_log_point(local.x, local.y, aligned);
    }
    return split_mean_log_turned_near_in_frame(target, source);
}

// The far images of a rectangular window's lattice (the CENTER mesher's), summed once per design. An image k of a source at
// s lies at shift_k + sigma_k(s), sigma_k one of four mirrors (x -> +-x, y -> +-y), with the weight f_k times the source's
// own; so the far series of the mean log (split_mean_log_aligned beyond 8 reaches) summed over the images of one mirror,
//   sum_k f_k [ln|d_k| - m2 Re(d_k^-2) / 2 - m4 Re(d_k^-4) / 4],  d_k = r - shift_k - sigma(s) = q - shift_k,  q = r - sigma(s),
// is three functions of q alone, tabulated on a grid over every q the window's sections reach and interpolated (cubic, per
// axis). An image is far, and enters the tables, when every pair of sections is beyond 8 reaches of it and the grid is
// fine against its distance; the others (the walls next to the window) are summed per entry as before.
struct FarLattice {
    struct Table {
        std::array<double, 2> origin{};  // q at node (0, 0)
        double step = 0;
        size_t nodesX = 0;
        size_t nodesY = 0;
        std::vector<double> values;  // per node: the three potential sums (log, second, fourth), then Re, Im of sum f (shift - q)^-(n+1), n = 0, 2, 4
    };
    std::array<int, 2> mirrorPerClass[4] = {{1, 1}, {-1, 1}, {1, -1}, {-1, -1}};
    std::vector<int> classPerImage;    // per image index: its mirror class, or -1 when not far (the conductor among them)
    static constexpr size_t valuesPerNode = 9;
    static constexpr size_t stencilNodes = 4;  // per axis, the nodes the cubic interpolation reads
    std::vector<size_t> nearImages;    // the image indices left to sum per entry, in order (classPerImage < 0)
    std::array<Table, 4> tables;
    std::array<bool, 4> used{};
    bool valid = false;

    // The images an entry sums itself, one by one: `numberImages` of them, or with the tables the near ones only.
    size_t summed_images(size_t numberImages) const { return valid ? nearImages.size() : numberImages; }
    size_t summed_image(size_t index) const { return valid ? nearImages[index] : index; }

    // `positions` and `imagesPerSource` (x, y, weight per image) of every source; `conductorIndexPerSource`; the largest reach
    // of any section; the operator tolerance.
    // `targets`: every point the lattice is read at (the q box spans targets minus mirrored sources).
    static FarLattice build(const std::vector<std::array<double, 2>>& positions, const std::vector<std::vector<std::array<double, 3>>>& imagesPerSource,
                            const std::vector<size_t>& conductorIndexPerSource, double maximumReach, double tolerance,
                            const std::vector<std::array<double, 2>>& targets) {
        FarLattice lattice;
        const size_t sources = positions.size();
        if (sources < 2) {
            return lattice;
        }
        const size_t images = imagesPerSource[0].size();
        for (const auto& list : imagesPerSource) {
            if (list.size() != images) {
                return lattice;
            }
        }
        double minimumX = std::numeric_limits<double>::max(), maximumX = std::numeric_limits<double>::lowest();
        double minimumY = minimumX, maximumY = maximumX;
        for (const auto& p : positions) {
            minimumX = std::min(minimumX, p[0]);
            maximumX = std::max(maximumX, p[0]);
            minimumY = std::min(minimumY, p[1]);
            maximumY = std::max(maximumY, p[1]);
        }
        double targetMinimumX = std::numeric_limits<double>::max(), targetMaximumX = std::numeric_limits<double>::lowest();
        double targetMinimumY = targetMinimumX, targetMaximumY = targetMaximumX;
        for (const auto& p : targets) {
            targetMinimumX = std::min(targetMinimumX, p[0]);
            targetMaximumX = std::max(targetMaximumX, p[0]);
            targetMinimumY = std::min(targetMinimumY, p[1]);
            targetMaximumY = std::max(targetMaximumY, p[1]);
        }
        if (targets.empty()) {
            return lattice;
        }
        const double scale = std::max({maximumX - minimumX, maximumY - minimumY, targetMaximumX - targetMinimumX, targetMaximumY - targetMinimumY, maximumReach, 1e-12});
        lattice.classPerImage.assign(images, -1);
        std::vector<std::array<double, 2>> shiftPerImage(images);
        std::vector<double> factorPerImage(images, 0.0);
        for (size_t k = 0; k < images; ++k) {
            if (k == conductorIndexPerSource[0]) {
                continue;
            }
            int found = -1;
            for (int c = 0; c < 4 && found < 0; ++c) {
                const auto& sigma = lattice.mirrorPerClass[c];
                const std::array<double, 2> shift{imagesPerSource[0][k][0] - sigma[0] * positions[0][0], imagesPerSource[0][k][1] - sigma[1] * positions[0][1]};
                const double factor = imagesPerSource[0][k][2] / imagesPerSource[0][conductorIndexPerSource[0]][2];
                bool all = true;
                for (size_t source = 1; source < sources && all; ++source) {
                    if (conductorIndexPerSource[source] != conductorIndexPerSource[0]) {
                        return lattice;
                    }
                    const auto& image = imagesPerSource[source][k];
                    all = std::abs(image[0] - shift[0] - sigma[0] * positions[source][0]) <= 1e-9 * scale &&
                          std::abs(image[1] - shift[1] - sigma[1] * positions[source][1]) <= 1e-9 * scale &&
                          std::abs(image[2] - factor * imagesPerSource[source][conductorIndexPerSource[source]][2]) <= 1e-12 * std::abs(image[2]);
                }
                if (all) {
                    found = c;
                    shiftPerImage[k] = shift;
                    factorPerImage[k] = factor;
                }
            }
            if (found < 0) {
                return lattice;  // not a mirror lattice: every image is summed per entry
            }
            lattice.classPerImage[k] = found;
        }
        // Per class, the q box: r over the sections' box, sigma(s) over its mirror.
        std::array<std::array<double, 4>, 4> boxPerClass;  // minX, maxX, minY, maxY
        for (int c = 0; c < 4; ++c) {
            const auto& sigma = lattice.mirrorPerClass[c];
            boxPerClass[c][0] = sigma[0] > 0 ? targetMinimumX - maximumX : targetMinimumX + minimumX;
            boxPerClass[c][1] = sigma[0] > 0 ? targetMaximumX - minimumX : targetMaximumX + maximumX;
            boxPerClass[c][2] = sigma[1] > 0 ? targetMinimumY - maximumY : targetMinimumY + minimumY;
            boxPerClass[c][3] = sigma[1] > 0 ? targetMaximumY - minimumY : targetMaximumY + maximumY;
        }
        // Far: beyond 8 summed reaches (the far series is what the entries take there) and at least `nodesPerDistance` grid
        // steps from the box at the class's step. The step is set by the nearest far image of the class.
        constexpr double nodesPerDistance = 24;
        std::array<double, 4> nearestFar;
        nearestFar.fill(std::numeric_limits<double>::max());
        const double minimumDistance = std::max(16 * maximumReach, 0.25 * scale);
        for (size_t k = 0; k < images; ++k) {
            const int c = lattice.classPerImage[k];
            if (c < 0) {
                continue;
            }
            const auto& box = boxPerClass[c];
            const double gapX = std::max({0.0, box[0] - shiftPerImage[k][0], shiftPerImage[k][0] - box[1]});
            const double gapY = std::max({0.0, box[2] - shiftPerImage[k][1], shiftPerImage[k][1] - box[3]});
            const double distance = std::hypot(gapX, gapY);
            if (distance < minimumDistance) {
                lattice.classPerImage[k] = -1;
                continue;
            }
            nearestFar[c] = std::min(nearestFar[c], distance);
        }
        (void) tolerance;
        for (int c = 0; c < 4; ++c) {
            if (nearestFar[c] == std::numeric_limits<double>::max()) {
                continue;
            }
            auto& table = lattice.tables[c];
            const auto& box = boxPerClass[c];
            table.step = nearestFar[c] / nodesPerDistance;
            // One node beyond each side, for the cubic stencil, which spans four: a box of no extent along an axis (every section
            // at one height, a single flat trace) still takes four.
            table.origin = {box[0] - table.step, box[2] - table.step};
            table.nodesX = std::max(stencilNodes, static_cast<size_t>(std::ceil((box[1] - box[0]) / table.step)) + 3);
            table.nodesY = std::max(stencilNodes, static_cast<size_t>(std::ceil((box[3] - box[2]) / table.step)) + 3);
            table.values.assign(valuesPerNode * table.nodesX * table.nodesY, 0.0);
            for (size_t j = 0; j < table.nodesY; ++j) {
                for (size_t i = 0; i < table.nodesX; ++i) {
                    const double qx = table.origin[0] + i * table.step;
                    const double qy = table.origin[1] + j * table.step;
                    double* node = &table.values[valuesPerNode * (j * table.nodesX + i)];
                    for (size_t k = 0; k < images; ++k) {
                        if (lattice.classPerImage[k] != c) {
                            continue;
                        }
                        const double dx = qx - shiftPerImage[k][0];
                        const double dy = qy - shiftPerImage[k][1];
                        const double d2 = dx * dx + dy * dy;
                        const double inverse4 = 1.0 / (d2 * d2);
                        node[0] += factorPerImage[k] * 0.5 * std::log(d2);
                        node[1] += factorPerImage[k] * (dx * dx - dy * dy) * inverse4;
                        node[2] += factorPerImage[k] * (dx * dx * dx * dx - 6 * dx * dx * dy * dy + dy * dy * dy * dy) * inverse4 * inverse4;
                        // D = shift - q = -(dx + j dy); 1 / D^(n+1) for n = 0, 2, 4.
                        const std::complex<double> inverse = 1.0 / std::complex<double>(-dx, -dy);
                        const std::complex<double> inverseSquared = inverse * inverse;
                        std::complex<double> term = inverse;
                        for (size_t order = 0; order < 3; ++order) {
                            node[3 + 2 * order] += factorPerImage[k] * term.real();
                            node[4 + 2 * order] += factorPerImage[k] * term.imag();
                            term *= inverseSquared;
                        }
                    }
                }
            }
            lattice.used[c] = true;
        }
        for (size_t k = 0; k < images; ++k) {
            if (lattice.classPerImage[k] < 0) {
                lattice.nearImages.push_back(k);
            }
        }
        lattice.valid = true;
        return lattice;
    }

    // Sum over the far images (all classes) of the far mean log between the target (at r, moments) and the source (at s), per
    // unit of the source's own weight.
    // The table values of class c at q, `first` to `first + count`, into out. The sums are kept in locals of a fixed number:
    // through `out` every step read and wrote memory, a fifth of the browser's time on a flat-wire flyback (ABT #4191).
    template <size_t first, size_t count>
    void interpolate(int c, double qx, double qy, double (&out)[count]) const {
        const auto& table = tables[c];
        const double u = (qx - table.origin[0]) / table.step;
        const double v = (qy - table.origin[1]) / table.step;
        if (table.nodesX < stencilNodes || table.nodesY < stencilNodes) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: a far-lattice table smaller than its interpolation stencil");
        }
        if (!(u >= 1 - 1e-9 && u <= static_cast<double>(table.nodesX - 2) + 1e-9 && v >= 1 - 1e-9 && v <= static_cast<double>(table.nodesY - 2) + 1e-9)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: a point outside the far-lattice table");
        }
        const size_t i0 = std::min(static_cast<size_t>(std::max(1.0, std::floor(u))), table.nodesX - 3);
        const size_t j0 = std::min(static_cast<size_t>(std::max(1.0, std::floor(v))), table.nodesY - 3);
        const double tu = u - static_cast<double>(i0);
        const double tv = v - static_cast<double>(j0);
        const double wu[4] = {-tu * (tu - 1) * (tu - 2) / 6, (tu + 1) * (tu - 1) * (tu - 2) / 2, -(tu + 1) * tu * (tu - 2) / 2, (tu + 1) * tu * (tu - 1) / 6};
        const double wv[4] = {-tv * (tv - 1) * (tv - 2) / 6, (tv + 1) * (tv - 1) * (tv - 2) / 2, -(tv + 1) * tv * (tv - 2) / 2, (tv + 1) * tv * (tv - 1) / 6};
        double sum[count] = {};
        for (size_t b = 0; b < 4; ++b) {
            const double* row = &table.values[valuesPerNode * ((j0 - 1 + b) * table.nodesX + (i0 - 1)) + first];
            for (size_t a = 0; a < 4; ++a) {
                const double weight = wu[a] * wv[b];
                for (size_t index = 0; index < count; ++index) {
                    sum[index] += weight * row[valuesPerNode * a + index];
                }
            }
        }
        for (size_t index = 0; index < count; ++index) {
            out[index] = sum[index];
        }
    }

    // (Hx, Hy) at the target point (x, y) of the far images of a source at s with the field moments `moments` (the
    // RectangleFieldKernel's, k = 0, 2, 4; a filament: 1, 0, 0), per unit of the source's own weight.
    std::pair<double, double> field(double x, double y, double sx, double sy, const double* moments) const {
        if (moments[1] == 0 && moments[2] == 0) {  // a filament, a square: only the first order is read
            return field_of_orders<1>(x, y, sx, sy, moments);
        }
        return field_of_orders<3>(x, y, sx, sy, moments);
    }

    template <size_t orders>
    std::pair<double, double> field_of_orders(double x, double y, double sx, double sy, const double* moments) const {
        double sumRe = 0;
        double sumIm = 0;
        for (int c = 0; c < 4; ++c) {
            if (!used[c]) {
                continue;
            }
            double values[2 * orders];
            interpolate<3>(c, x - mirrorPerClass[c][0] * sx, y - mirrorPerClass[c][1] * sy, values);
            for (size_t order = 0; order < orders; ++order) {
                sumRe += moments[order] * values[2 * order];
                sumIm += moments[order] * values[2 * order + 1];
            }
        }
        const double prefactor = 1.0 / (2.0 * std::numbers::pi);
        return {prefactor * sumIm, prefactor * sumRe};
    }

    double mean_log(const SplitSection& target, const SplitSection& source) const {
        const double m2 = target.moment2() + source.moment2();
        const double m4 = target.moment4() + 6 * target.moment2() * source.moment2() + source.moment4();
        double sum = 0;
        for (int c = 0; c < 4; ++c) {
            if (!used[c]) {
                continue;
            }
            double values[3];
            interpolate<0>(c, target.x - mirrorPerClass[c][0] * source.x, target.y - mirrorPerClass[c][1] * source.y, values);
            sum += values[0] - m2 * values[1] / 2 - m4 * values[2] / 4;
        }
        return sum;
    }
};


// A rectangle's field in the window frame: its kernel read in the rectangle's own frame (turned by `angle`), turned back.
std::pair<double, double> turned_rectangle_field(const RectangleFieldKernel& kernel, double angle, double dx, double dy, double current) {
    if (angle == 0) {
        return kernel.field(dx, dy, current);
    }
    const double cosine = std::cos(angle);
    const double sine = std::sin(angle);
    auto [fieldX, fieldY] = kernel.field(dx * cosine + dy * sine, -dx * sine + dy * cosine, current);
    return {fieldX * cosine - fieldY * sine, fieldX * sine + fieldY * cosine};
}

// Where a CENTER-mesher inducing point acts, by its label, and whether it is the core's reply rather than the conductor.
std::pair<ToroidRegion, bool> region_of_inducing_label(const std::optional<std::string>& label) {
    if (!label) {
        return {ToroidRegion::EVERYWHERE, false};
    }
    const auto& text = label.value();
    if (text == toroidBoreConductorLabel) {
        return {ToroidRegion::BORE, false};
    }
    if (text == toroidBoreReplyLabel) {
        return {ToroidRegion::BORE, true};
    }
    if (text == toroidExteriorConductorLabel) {
        return {ToroidRegion::EXTERIOR, false};
    }
    if (text == toroidExteriorReplyLabel) {
        return {ToroidRegion::EXTERIOR, true};
    }
    return {ToroidRegion::EVERYWHERE, is_image_label(label)};
}

// The region of a toroid's plane a point is in (bore, ferrite or outside); EVERYWHERE off a toroid. On a multi-window core
// (ABT #2267) also the window regions: a source acts only in its own window (one outside the core only outside them).
struct ToroidRegions {
    bool toroid = false;
    double innerRadiusSquared = 0;
    double outerRadiusSquared = 0;
    std::vector<WindowRegion> windows;
    static ToroidRegions of(Core& core) {
        ToroidRegions regions;
        if (core.get_shape_family() != CoreShapeFamily::T) {
            if (core.get_processed_description() && core.get_processed_description()->get_winding_windows().size() > 1) {
                regions.windows = CoilMesher::window_regions(core);
            }
            return regions;
        }
        auto dimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
        regions.toroid = true;
        regions.innerRadiusSquared = dimensions["B"] * dimensions["B"] / 4;
        regions.outerRadiusSquared = dimensions["A"] * dimensions["A"] / 4;
        return regions;
    }
    ToroidRegion at(double x, double y) const {
        if (!toroid) {
            return ToroidRegion::EVERYWHERE;
        }
        const double radiusSquared = x * x + y * y;
        if (radiusSquared < innerRadiusSquared) {
            return ToroidRegion::BORE;
        }
        if (radiusSquared > outerRadiusSquared) {
            return ToroidRegion::EXTERIOR;
        }
        return ToroidRegion::FERRITE;
    }
    // Whether a source acting in `region` reaches the point.
    bool reaches(ToroidRegion region, double x, double y) const {
        return region == ToroidRegion::EVERYWHERE || region == at(x, y);
    }
    std::optional<size_t> window_at(double x, double y) const {
        for (size_t windowIndex = 0; windowIndex < windows.size(); ++windowIndex) {
            if (windows[windowIndex].contains(x, y)) {
                return windowIndex;
            }
        }
        return std::nullopt;
    }
    // Whether a source (anything with a region and a window) reaches the point.
    template <typename Source>
    bool reaches(const Source& source, double x, double y) const {
        return reaches(source.region, x, y) && (windows.empty() || source.window == window_at(x, y));
    }
    // The form a kernel gated by `reaches` takes at a point (HierarchicalMatrix::PointForm): all that `reaches` reads of it.
    size_t form_at(const std::array<double, 2>& point) const {
        constexpr size_t numberRegions = static_cast<size_t>(ToroidRegion::FERRITE) + 1;
        const auto window = windows.empty() ? std::nullopt : window_at(point[0], point[1]);
        return static_cast<size_t>(at(point[0], point[1])) + numberRegions * (window ? window.value() + 1 : 0);
    }
};

// The potentials of a window's wall sheets over the sections they were already summed for (ABT #4191). The sum over the
// sheets, in their order, depends on the section and on the sheets alone, so every band of a split and every operating
// point with the same sheets share it: kept per set of sheets (the last few sets used, compared bit for bit), shared by
// every thread. clear_split_operators_cache() empties it with the split's operators.
class WallPotentialsOfSheets {
  public:
    struct Section {
        std::array<double, 7> values;
        bool operator==(const Section& other) const { return std::memcmp(values.data(), other.values.data(), sizeof(values)) == 0; }
    };
    struct SectionHash {
        size_t operator()(const Section& section) const {
            uint64_t hash = 0;
            for (double value : section.values) {
                uint64_t bits;
                std::memcpy(&bits, &value, sizeof(bits));
                hash = (hash ^ bits) * 0x9E3779B97F4A7C15ull;
                hash ^= hash >> 32;
            }
            return static_cast<size_t>(hash);
        }
    };
    struct Sums {
        std::vector<double> sheets;
        std::mutex mutex;
        std::unordered_map<Section, double, SectionHash> perSection;
    };
    std::shared_ptr<Sums> sums;

    // Whether the section's sum is known; then it is written to `potential`.
    bool find(const SplitSection& section, double& potential) const {
        std::lock_guard<std::mutex> lock(sums->mutex);
        const auto found = sums->perSection.find(key_of(section));
        if (found == sums->perSection.end()) {
            return false;
        }
        potential = found->second;
        return true;
    }
    void keep(const SplitSection& section, double potential) const {
        constexpr size_t maximumSections = 65536;  // a few MB: sections past it are summed each time
        std::lock_guard<std::mutex> lock(sums->mutex);
        if (sums->perSection.size() < maximumSections) {
            sums->perSection.emplace(key_of(section), potential);
        }
    }

  private:
    // Every field of the section that split_mean_log reads.
    static Section key_of(const SplitSection& section) {
        return {{section.x, section.y, section.halfWidth, section.halfHeight, section.radius, section.round ? 1.0 : 0.0, section.angle}};
    }
};

WallPotentialsOfSheets wall_potentials_of(const std::vector<WindowWallSheet>& sheets) {
    constexpr size_t maximumSheetSets = 4;
    static std::mutex mutex;
    static std::list<std::shared_ptr<WallPotentialsOfSheets::Sums>> sets;
    static size_t generation = 0;
    std::vector<double> key;
    key.reserve(5 * sheets.size());
    for (const auto& sheet : sheets) {
        key.insert(key.end(), {sheet.start[0], sheet.start[1], sheet.end[0], sheet.end[1], sheet.current});
    }
    std::lock_guard<std::mutex> lock(mutex);
    if (const size_t current = splitOperatorsCacheGeneration.load(); generation != current) {
        sets.clear();
        generation = current;
    }
    for (auto set = sets.begin(); set != sets.end(); ++set) {
        if ((*set)->sheets.size() == key.size() && std::memcmp((*set)->sheets.data(), key.data(), key.size() * sizeof(double)) == 0) {
            sets.splice(sets.begin(), sets, set);
            return {sets.front()};
        }
    }
    auto fresh = std::make_shared<WallPotentialsOfSheets::Sums>();
    fresh->sheets = std::move(key);
    sets.push_front(fresh);
    if (sets.size() > maximumSheetSets) {
        sets.pop_back();
    }
    return {std::move(fresh)};
}

// A source of the screened width-cell model (FlatTurnCells): a cell of a flat turn, or one of its two face sheets, with
// the image lattice of the CENTER mesher (the turns' own lattice and image factors, so the cells and the face sheets are
// imaged exactly like the turns they cut).
struct FlatCellSource {
    size_t flatIndex = 0;
    size_t cellIndex = 0;     // within its flat turn
    size_t globalCell = 0;    // over every flat turn, in order
    size_t turnIndex = 0;
    // 0: the cell itself; +1 / -1: its face sheet on the +normal / -normal side of the conductor (normal = thin axis).
    int kind = 0;
    // The field-frame current of this source per unit of its unknown: 1 for a cell (its current), and for a face sheet
    // the sign it carries D with (see ParallelCurrentSplit::cellReactionPerFrequency).
    double sign = 1;
    SplitSection section;
    RectangleFieldKernel kernel;
    struct Image {
        double x;
        double y;
        double weight;
        bool isImage;
        ToroidRegion region;  // where it acts (a toroid's images act in one region of the ring)
        std::optional<size_t> window = std::nullopt;  // on a multi-window core, the window it acts in (ABT #2267)
    };
    std::vector<Image> images;
};

// The face sheet's sign: a section wide along x carries -D on its +y face and +D on its -y face; one wide along y carries
// +D on its +x face and -D on its -x face (in the conductor's own frame). In the field kernels' own sign convention
// (RectangleFieldKernel: a filament I at z0 gives Hy + j Hx = I / (2 pi (z0 - z)), opposite to the right-hand rule) both
// put +D / w of field along the faces inside the cell. The slab's reaction screens: D / w = -(s coth s - 1) H, H the field
// inside the cell from every source including its own turn's sheets (see reaction_per_field_at). (Until 2026-11-09 D
// reinforced the field instead: the foil beside the column-side one of the E 42 foil stacks read 2.1-2.5x 2D OMFEM, and
// 1.00x with the screening sign.)
double flat_face_sign(bool wideAlongX, int kind) {
    return wideAlongX ? -static_cast<double>(kind) : static_cast<double>(kind);
}

std::vector<FlatCellSource> build_flat_cell_sources(const std::vector<FlatTurnCells>& flatTurns, const std::vector<Turn>& turns, std::vector<Wire>& wirePerWinding,
                                                    const std::vector<size_t>& windingPerTurn, Core& core, bool axisymmetricWindow) {
    std::vector<FlatCellSource> sources;
    CoilMesherCenterModel mesher;
    mesher.axisymmetricWindow = axisymmetricWindow;
    size_t globalCell = 0;
    for (size_t flatIndex = 0; flatIndex < flatTurns.size(); ++flatIndex) {
        const auto& flat = flatTurns[flatIndex];
        const Turn& turn = turns.at(flat.turnIndex);
        Wire& wire = wirePerWinding.at(windingPerTurn.at(flat.turnIndex));
        const double sheetThickness = FlatTurnCells::faceSheetThicknessInThicknesses * flat.thickness;
        for (size_t cellIndex = 0; cellIndex < flat.cellCentres.size(); ++cellIndex, ++globalCell) {
            const double along = flat.cellCentres[cellIndex];
            const double halfCell = flat.cellWidths[cellIndex] / 2;
            for (int kind : {0, 1, -1}) {
                if (kind != 0 && !flat.cellScreened.at(cellIndex)) {
                    continue;  // an end piece has no face sheets (FlatTurnCells::cellScreened)
                }
                FlatCellSource source;
                source.flatIndex = flatIndex;
                source.cellIndex = cellIndex;
                source.globalCell = globalCell;
                source.turnIndex = flat.turnIndex;
                source.kind = kind;
                source.sign = kind == 0 ? 1.0 : flat_face_sign(flat.wideAlongX, kind);
                // Across the thin axis: the cell spans its height (the thickness, or an end piece's share of it); a face
                // sheet sits just inside the conductor's face (a piece's sheets carry nothing, see reaction_per_field_at).
                const double offset = kind == 0 ? flat.cellOffsets.at(cellIndex) : kind * (flat.cellHeights.at(cellIndex) / 2 - sheetThickness / 2);
                const double halfThin = kind == 0 ? flat.cellHeights.at(cellIndex) / 2 : sheetThickness / 2;
                if (flat.angle == 0) {
                    if (flat.wideAlongX) {
                        source.section.x = along;
                        source.section.y = flat.centreY + offset;
                    }
                    else {
                        source.section.x = flat.centreX + offset;
                        source.section.y = along;
                    }
                }
                else {
                    // In the conductor's frame: along its wide axis, then across it (its thin axis, the normal).
                    const auto [lineX, lineY] = flat.position(along);
                    const double normalX = flat.wideAlongX ? -std::sin(flat.angle) : std::cos(flat.angle);
                    const double normalY = flat.wideAlongX ? std::cos(flat.angle) : std::sin(flat.angle);
                    source.section.x = lineX + offset * normalX;
                    source.section.y = lineY + offset * normalY;
                    source.section.angle = flat.angle;
                }
                source.section.halfWidth = flat.wideAlongX ? halfCell : halfThin;
                source.section.halfHeight = flat.wideAlongX ? halfThin : halfCell;
                source.kernel = RectangleFieldKernel(source.section.halfWidth, source.section.halfHeight);
                // The crossing alone, at the source: a toroid's return crossing is meshed as a conductor of its own (its
                // field-frame sign is in the cell's current, as for every cell).
                Turn located = turn;
                located.set_coordinates(std::vector<double>{source.section.x, source.section.y});
                located.set_additional_coordinates(std::nullopt);
                for (const auto& point : mesher.generate_mesh_inducing_turn(located, wire, flat.turnIndex, turn.get_length(), core)) {
                    const auto [region, isImage] = region_of_inducing_label(point.get_label());
                    source.images.push_back({point.get_point()[0], point.get_point()[1], point.get_value(), isImage, region, window_of_label(point.get_label())});
                }
                sources.push_back(std::move(source));
            }
        }
    }
    return sources;
}

std::shared_ptr<const FlatCellFieldOperator> build_flat_cell_field_operator(const ParallelCurrentSplit& split, const std::vector<Turn>& turns,
                                                                            std::vector<Wire>& wirePerWinding, const std::vector<size_t>& windingPerTurn, Core& core,
                                                                            const std::vector<FieldPoint>& inducedPoints, const std::vector<bool>& skipPoint,
                                                                            const std::optional<AxisymmetricWindow>& axisymmetricWindow) {
    constexpr double tolerance = FlatTurnCells::operatorTolerance;  // the split's own operator accuracy
    const auto sources = build_flat_cell_sources(split.single_flat_turns(), turns, wirePerWinding, windingPerTurn, core, axisymmetricWindow.has_value());
    const auto toroidRegions = ToroidRegions::of(core);
    // The operators depend on the sources, the points and the window alone, not on frequency or temperature: a repeated
    // call on the same design (each operating point evaluates every band's pass again, ABT #4191) reuses them from one
    // cache shared by every thread, like the split's cell operators (OperatorCache), keyed by every input they are computed from.
    constexpr size_t maximumCachedValues = 8 * 1024 * 1024;         // 64 MB, one entry
    constexpr size_t maximumSharedValues = 12 * 1024 * 1024;        // 96 MB, every entry together (ABT #4225)
    std::vector<double> key;
    key.reserve(16 * sources.size() + 4 * sources.size() * sources.front().images.size() + 5 * inducedPoints.size());
    key.insert(key.end(), {static_cast<double>(sources.size()), static_cast<double>(inducedPoints.size()), tolerance, axisymmetricWindow ? 1.0 : 0.0,
                           axisymmetricWindow ? axisymmetricWindow->post_radius() : 0.0, axisymmetricWindow ? axisymmetricWindow->outer_radius() : 0.0,
                           axisymmetricWindow ? axisymmetricWindow->bottom() : 0.0, axisymmetricWindow ? axisymmetricWindow->top() : 0.0});
    for (const auto& source : sources) {
        key.insert(key.end(), {static_cast<double>(source.flatIndex), static_cast<double>(source.cellIndex), static_cast<double>(source.kind),
                               static_cast<double>(source.turnIndex), source.sign, source.kernel.a, source.kernel.b, source.section.x, source.section.y,
                               source.section.angle, static_cast<double>(source.images.size())});
        for (const auto& image : source.images) {
            // Small whole numbers, packed exactly: the image's flag, its region and its window.
            const double where = (image.isImage ? 1.0 : 0.0) + 2.0 * static_cast<double>(image.region) + 16.0 * (image.window ? 1.0 + static_cast<double>(image.window.value()) : 0.0);
            key.insert(key.end(), {image.x, image.y, image.weight, where});
        }
    }
    // What gates a source at a point (ABT #2691): the toroid's regions and a multi-window core's windows; and the turns
    // a point's index is checked against.
    key.insert(key.end(), {toroidRegions.toroid ? 1.0 : 0.0, toroidRegions.innerRadiusSquared, toroidRegions.outerRadiusSquared,
                           static_cast<double>(toroidRegions.windows.size()), static_cast<double>(turns.size())});
    for (const auto& window : toroidRegions.windows) {
        key.insert(key.end(), {window.x0, window.y0, window.x1, window.y1});
    }
    for (size_t pointIndex = 0; pointIndex < inducedPoints.size(); ++pointIndex) {
        const auto& point = inducedPoints[pointIndex];
        const auto inducedTurn = point.get_turn_index();
        const bool cellSample = point.get_label() && point.get_label().value() == "cellsample";
        key.insert(key.end(), {skipPoint[pointIndex] ? 1.0 : 0.0, point.get_point()[0], point.get_point()[1],
                               inducedTurn ? static_cast<double>(inducedTurn.value()) : -1.0, cellSample ? 1.0 : 0.0});
    }
    static OperatorCache<FlatCellFieldOperator> cache(maximumSharedValues);
    if (auto found = cache.find(key)) {
        return found;
    }

    // Per cell: its own source and its two face sheets.
    size_t numberCells = 0;
    for (const auto& source : sources) {
        numberCells = std::max(numberCells, source.globalCell + 1);
    }
    auto result = std::make_shared<FlatCellFieldOperator>();
    std::vector<size_t> cellSourcePerCell(numberCells);
    std::vector<std::vector<size_t>> faceSourcesPerCell(numberCells);  // none for an end piece
    std::vector<std::vector<size_t>> cellsPerTurn(turns.size());
    result->flatIndexPerCell.assign(numberCells, 0);
    result->cellIndexPerCell.assign(numberCells, 0);
    for (size_t sourceIndex = 0; sourceIndex < sources.size(); ++sourceIndex) {
        const auto& source = sources[sourceIndex];
        if (source.kind == 0) {
            cellSourcePerCell[source.globalCell] = sourceIndex;
            result->flatIndexPerCell[source.globalCell] = source.flatIndex;
            result->cellIndexPerCell[source.globalCell] = source.cellIndex;
            cellsPerTurn.at(source.turnIndex).push_back(source.globalCell);
        }
        else {
            faceSourcesPerCell[source.globalCell].push_back(sourceIndex);
        }
    }
    std::vector<size_t> pointPerRow;
    result->rowPerInducedPoint.assign(inducedPoints.size(), std::nullopt);
    std::vector<std::array<double, 2>> rowPoints;
    for (size_t pointIndex = 0; pointIndex < inducedPoints.size(); ++pointIndex) {
        if (skipPoint[pointIndex]) {
            continue;
        }
        result->rowPerInducedPoint[pointIndex] = pointPerRow.size();
        pointPerRow.push_back(pointIndex);
        rowPoints.push_back({inducedPoints[pointIndex].get_point()[0], inducedPoints[pointIndex].get_point()[1]});
    }
    std::vector<std::array<double, 2>> columnPoints(2 * numberCells);
    for (size_t cell = 0; cell < numberCells; ++cell) {
        const auto& section = sources[cellSourcePerCell[cell]].section;
        columnPoints[cell] = {section.x, section.y};
        columnPoints[numberCells + cell] = {section.x, section.y};
    }
    // A round-post window: every source is a ring (its rectangle plus the ring's curvature part), and per column the
    // correction meeting the post face and the outer wall for its conductors (the images are the plates').
    std::vector<AxisymmetricWindow::Correction> correctionPerColumn;
    std::vector<std::optional<AxisymmetricWindow::PointBasis>> basisPerRow;
    if (axisymmetricWindow) {
        correctionPerColumn.resize(2 * numberCells);
        for (size_t column = 0; column < 2 * numberCells; ++column) {
            auto mismatch = axisymmetricWindow->empty_mismatch();
            std::vector<size_t> columnSources;
            if (column < numberCells) {
                columnSources.push_back(cellSourcePerCell[column]);
            }
            else {
                columnSources.assign(faceSourcesPerCell[column - numberCells].begin(), faceSourcesPerCell[column - numberCells].end());
            }
            for (size_t sourceIndex : columnSources) {
                const auto& source = sources[sourceIndex];
                for (const auto& image : source.images) {
                    if (!image.isImage) {
                        add_rectangle_to_wall_mismatch(axisymmetricWindow.value(), mismatch, image.weight * source.sign, image.x, image.y,
                                                       source.section.halfWidth, source.section.halfHeight);
                    }
                }
            }
            correctionPerColumn[column] = axisymmetricWindow->solve(mismatch);
        }
        basisPerRow.resize(pointPerRow.size());
        for (size_t row = 0; row < pointPerRow.size(); ++row) {
            const auto& point = inducedPoints[pointPerRow[row]].get_point();
            if (axisymmetricWindow->contains(std::abs(point[0]), point[1])) {
                basisPerRow[row] = axisymmetricWindow->basis_at(std::abs(point[0]), point[1]);
            }
        }
    }
    // A rectangular window's far lattice images, summed once (FarLattice), for the operator's entries.
    FarLattice farLattice;
    if (!axisymmetricWindow && !toroidRegions.toroid) {
        bool plain = true;
        double maximumReach = 0;
        std::vector<std::array<double, 2>> positions;
        std::vector<std::vector<std::array<double, 3>>> imagesPerSource;
        std::vector<size_t> conductorIndex;
        for (const auto& source : sources) {
            plain = plain && source.section.angle == 0;
            maximumReach = std::max(maximumReach, source.section.reach());
            positions.push_back({source.section.x, source.section.y});
            imagesPerSource.emplace_back();
            size_t conductor = source.images.size();
            for (size_t k = 0; k < source.images.size(); ++k) {
                plain = plain && !source.images[k].window;
                imagesPerSource.back().push_back({source.images[k].x, source.images[k].y, source.images[k].weight});
                if (!source.images[k].isImage) {
                    conductor = k;
                }
            }
            conductorIndex.push_back(conductor);
        }
        if (plain && std::none_of(conductorIndex.begin(), conductorIndex.end(), [&](size_t k) { return k >= imagesPerSource.front().size(); })) {
            farLattice = FarLattice::build(positions, imagesPerSource, conductorIndex, maximumReach, tolerance, rowPoints);
        }
    }
    // The field at a point of the sources of a column. `include` picks the images taken (all of them for the operator,
    // which alone takes the wall correction: it is the core's reply, never taken back out).
    auto column_field = [&](size_t row, size_t column, const auto& include, bool withCorrection = false) {
        const auto& point = inducedPoints[pointPerRow[row]];
        const double x = point.get_point()[0];
        const double y = point.get_point()[1];
        double fieldX = 0;
        double fieldY = 0;
        // The operator itself (withCorrection) takes the far images from the lattice's tables.
        const bool farTable = withCorrection && farLattice.valid;
        auto add_source = [&](size_t sourceIndex) {
            const auto& source = sources[sourceIndex];
            const size_t summedImages = farTable ? farLattice.nearImages.size() : source.images.size();  // the conductor among them
            for (size_t index = 0; index < summedImages; ++index) {
                const auto& image = source.images[farTable ? farLattice.nearImages[index] : index];
                if (farTable && !image.isImage) {
                    const auto [farX, farY] = farLattice.field(x, y, source.section.x, source.section.y, source.kernel.moments);
                    fieldX += image.weight * source.sign * farX;
                    fieldY += image.weight * source.sign * farY;
                }
                const double dx = x - image.x;
                const double dy = y - image.y;
                if (!toroidRegions.reaches(image, x, y) || !include(source, image, dx, dy)) {
                    continue;
                }
                auto [hx, hy] = turned_rectangle_field(source.kernel, source.section.angle, dx, dy, image.weight * source.sign);
                fieldX += hx;
                fieldY += hy;
                if (axisymmetricWindow) {
                    auto [curvatureX, curvatureY] = axisymmetric_rectangle_curvature_field(image.weight * source.sign, image.x, image.y, source.kernel.a,
                                                                                           source.kernel.b, source.section.angle, x, y);
                    fieldX += curvatureX;
                    fieldY += curvatureY;
                }
            }
        };
        if (column < numberCells) {
            add_source(cellSourcePerCell[column]);
        }
        else {
            for (size_t face : faceSourcesPerCell[column - numberCells]) {
                add_source(face);
            }
        }
        if (withCorrection && axisymmetricWindow && basisPerRow[row]) {
            auto [correctionR, correctionZ] = AxisymmetricWindow::correction_field(correctionPerColumn[column], basisPerRow[row].value());
            fieldX += x < 0 ? -correctionR : correctionR;
            fieldY += correctionZ;
        }
        if (std::isnan(fieldX) || std::isnan(fieldY)) {
            throw NaNResultException("Width cells: NaN field of a cell source");
        }
        return std::pair<double, double>{fieldX, fieldY};
    };
    auto every_image = [](const FlatCellSource&, const FlatCellSource::Image&, double, double) { return true; };
    {
        auto components = HierarchicalMatrix::build_set(rowPoints, columnPoints, [&](size_t row, size_t column, double* values) {
            const auto [fieldX, fieldY] = column_field(row, column, every_image, true);
            values[0] = fieldX;
            values[1] = fieldY;
        }, 2, tolerance, [&](const std::array<double, 2>& point) { return toroidRegions.form_at(point); },
           // Every entry is the field of its column's sources at its row's point alone (HierarchicalMatrix::EntryPurity).
           HierarchicalMatrix::EntryPurity{std::vector<char>(rowPoints.size(), 0), std::vector<char>(columnPoints.size(), 0)});
        result->fieldX = std::move(components[0]);
        result->fieldY = std::move(components[1]);
    }
    // A turn's own conductor, taken back out of every point of the turn but its cell samples, as for any turn (the skin
    // model's). The cell samples, on the conductor's faces, keep it: the slab is fed the mean of the TOTAL field along its
    // two faces (ABT #2528). The turn's net current is coplanar and leaves that mean, but its screening does not stay
    // inside a strip of finite width: on the gapped ETD 49 stack of 2 x 1 mm bars the field along their faces without it
    // was 0.72x 2-D OMFEM's on every bar, with it the channels between the bars read OMFEM's field.
    for (size_t row = 0; row < pointPerRow.size(); ++row) {
        const auto& point = inducedPoints[pointPerRow[row]];
        const auto inducedTurn = point.get_turn_index();
        if (!inducedTurn || inducedTurn.value() < 0 || static_cast<size_t>(inducedTurn.value()) >= turns.size()) {
            continue;
        }
        if (point.get_label() && point.get_label().value() == "cellsample") {
            continue;
        }
        for (size_t cell : cellsPerTurn[static_cast<size_t>(inducedTurn.value())]) {
            auto ownCell = column_field(row, cell, [](const FlatCellSource&, const FlatCellSource::Image& image, double, double) { return !image.isImage; });
            auto ownFaces = column_field(row, numberCells + cell, [](const FlatCellSource&, const FlatCellSource::Image& image, double, double) { return !image.isImage; });
            result->fieldX.add_sparse(row, cell, -ownCell.first);
            result->fieldY.add_sparse(row, cell, -ownCell.second);
            result->fieldX.add_sparse(row, numberCells + cell, -ownFaces.first);
            result->fieldY.add_sparse(row, numberCells + cell, -ownFaces.second);
        }
    }
    if (const size_t stored = result->stored_values(); stored <= maximumCachedValues) {
        const size_t values = stored + key.size();
        cache.keep(std::move(key), result, values, {design_of(turns), split.solvedAtAmbient});
    }
    return result;
}

} // namespace

double FlatTurnCells::along(double x, double y) const {
    const double cosine = std::cos(angle);
    const double sine = std::sin(angle);
    return wideAlongX ? x * cosine + y * sine : -x * sine + y * cosine;
}

std::pair<double, double> FlatTurnCells::position(double alongCoordinate) const {
    if (angle == 0) {
        return wideAlongX ? std::pair<double, double>{alongCoordinate, centreY} : std::pair<double, double>{centreX, alongCoordinate};
    }
    const double offset = alongCoordinate - along(centreX, centreY);
    const double cosine = std::cos(angle);
    const double sine = std::sin(angle);
    return wideAlongX ? std::pair<double, double>{centreX + offset * cosine, centreY + offset * sine}
                      : std::pair<double, double>{centreX - offset * sine, centreY + offset * cosine};
}

std::vector<double> FlatTurnCells::calculate_cell_widths(double width, double thickness, double edgeCellWidth) {
    if (!(width > 0) || !(thickness > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Width cells: a flat conductor needs a positive width and thickness");
    }
    if (width < minimumAspectRatio * thickness) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: a conductor " + std::to_string(width) + " m wide and " + std::to_string(thickness) +
                                    " m thick is not flat (its width is under " + std::to_string(minimumAspectRatio) + " thicknesses)");
    }
    if (!(edgeCellWidth > 0) || edgeCellWidth > thickness) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the edge cell width " + std::to_string(edgeCellWidth) +
                                    " m is not between 0 and the conductor's thickness " + std::to_string(thickness) + " m");
    }
    const double halfWidth = width / 2;
    const double maximumCellWidth = maximumCellWidthInThicknesses * thickness;
    std::vector<double> half;
    double accumulated = 0;
    double cellWidth = edgeCellWidth;
    while (accumulated + cellWidth < halfWidth) {
        half.push_back(cellWidth);
        accumulated += cellWidth;
        if (half.size() >= endCellCount) {
            cellWidth = std::min(cellWidth * cellGrowth, maximumCellWidth);
        }
    }
    const double remainder = halfWidth - accumulated;
    if (half.empty() || remainder >= cellWidth / 2) {
        half.push_back(remainder);
    }
    else {
        half.back() += remainder;
    }
    std::vector<double> widths = half;
    widths.insert(widths.end(), half.rbegin(), half.rend());
    return widths;
}

std::vector<double> FlatTurnCells::calculate_end_piece_heights(double thickness, double edgeCellWidth) {
    if (!(edgeCellWidth > 0)) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the end pieces need a positive edge cell width, got " + std::to_string(edgeCellWidth));
    }
    if (!(thickness > 2 * edgeCellWidth)) {
        return {};
    }
    std::vector<double> half;
    double filled = 0;
    double height = edgeCellWidth;
    while (filled + height < thickness / 2) {
        half.push_back(height);
        filled += height;
        if (half.size() >= 2) {
            height *= cellGrowth;
        }
    }
    const double rest = thickness / 2 - filled;
    if (rest > 0) {
        if (!half.empty() && rest < half.back() / 2) {
            half.back() += rest;
        }
        else {
            half.push_back(rest);
        }
    }
    std::vector<double> heights = half;
    heights.insert(heights.end(), half.rbegin(), half.rend());
    return heights;
}

double FlatTurnCells::calculate_mean_half_thickness(double thickness, double edgeRadius, double nearEnd, double farEnd) {
    if (!(edgeRadius >= 0) || !(edgeRadius <= thickness / 2 * (1 + 1e-9))) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: edge radius " + std::to_string(edgeRadius) + " m is not between 0 and half the thickness " +
                                    std::to_string(thickness / 2) + " m");
    }
    if (!(farEnd > nearEnd) || nearEnd < 0) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: no stretch of the conductor between " + std::to_string(nearEnd) + " and " + std::to_string(farEnd) + " m from its end");
    }
    const double r = std::min(edgeRadius, thickness / 2);
    if (r == 0 || nearEnd >= r) {
        return thickness / 2;
    }
    // Within r of the end the half-thickness is t/2 - r + sqrt(r^2 - (r - u)^2); integrate it with s = r - u.
    const auto arc = [r](double s) { return (s * std::sqrt(std::max(0.0, r * r - s * s)) + r * r * std::asin(std::clamp(s / r, -1.0, 1.0))) / 2; };
    const double roundedEnd = std::min(farEnd, r);
    const double rounded = (thickness / 2 - r) * (roundedEnd - nearEnd) + arc(r - nearEnd) - arc(r - roundedEnd);
    const double straight = (farEnd - roundedEnd) * thickness / 2;
    return (rounded + straight) / (farEnd - nearEnd);
}

void FlatTurnCells::cut_end_cells_into_pieces(FlatTurnCells& flat, double edgeCellWidth) {
    const size_t numberColumns = flat.cellWidths.size();
    if (flat.cellCentres.size() != numberColumns || flat.cellLengthRatios.size() != numberColumns || numberColumns == 0) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: " + std::to_string(numberColumns) + " cell widths, " + std::to_string(flat.cellCentres.size()) +
                                    " centres and " + std::to_string(flat.cellLengthRatios.size()) + " length ratios");
    }
    // The pieces are graded from endPieceFirstHeightInEdgeCells edge cells at the faces (half a skin depth), from one edge
    // cell at an end near a gap mouth (FlatTurnCells::startNearGap).
    const double pieceEdge = edgeCellWidth * endPieceFirstHeightInEdgeCells;
    const bool pieces = !calculate_end_piece_heights(flat.thickness, pieceEdge).empty();
    const double widest = endPieceWidthInEdgeCells * edgeCellWidth * (1 + 1e-9);
    const double start = flat.cellCentres.front() - flat.cellWidths.front() / 2;
    const double stop = flat.cellCentres.back() + flat.cellWidths.back() / 2;
    // A column no wider than a skin depth is cut into pieces (they resolve the end face); every column reaching into the
    // rounded edges is as thick as the outline's mean over its width (a full cell there is thinner than the conductor).
    std::vector<bool> cut(numberColumns, false);
    if (pieces) {
        for (size_t column = 0; column < numberColumns && flat.cellWidths[column] <= widest; ++column) {
            cut[column] = true;
        }
        for (size_t column = numberColumns; column > 0 && flat.cellWidths[column - 1] <= widest; --column) {
            cut[column - 1] = true;
        }
    }
    std::vector<double> centres, widths, lengthRatios, offsets, heights;
    std::vector<bool> screened;
    for (size_t column = 0; column < numberColumns; ++column) {
        const double columnLeft = flat.cellCentres[column] - flat.cellWidths[column] / 2;
        if (!cut[column]) {
            const double fromStart = columnLeft - start;
            const double fromStop = stop - (columnLeft + flat.cellWidths[column]);
            const double nearEnd = std::max(0.0, std::min(fromStart, fromStop));
            centres.push_back(flat.cellCentres[column]);
            widths.push_back(flat.cellWidths[column]);
            lengthRatios.push_back(flat.cellLengthRatios[column]);
            offsets.push_back(0.0);
            heights.push_back(2 * calculate_mean_half_thickness(flat.thickness, flat.edgeRadius, nearEnd, nearEnd + flat.cellWidths[column]));
            screened.push_back(true);
            continue;
        }
        // A column wider than a skin depth (four edge cells) is split into equal sub-columns no wider than that first.
        const size_t parts = static_cast<size_t>(std::ceil(flat.cellWidths[column] / widest));
        const double partWidth = flat.cellWidths[column] / static_cast<double>(parts);
        for (size_t part = 0; part < parts; ++part) {
            const double partLeft = columnLeft + static_cast<double>(part) * partWidth;
            const double fromStart = partLeft - start;
            const double fromStop = stop - (partLeft + partWidth);
            const double nearEnd = std::max(0.0, std::min(fromStart, fromStop));
            // The sub-column's height is the outline's mean over its width (its area is the conductor's there); pieces are
            // graded from its faces inwards as on a full-thickness column.
            const double localThickness = 2 * calculate_mean_half_thickness(flat.thickness, flat.edgeRadius, nearEnd, nearEnd + partWidth);
            const bool nearGap = fromStart <= fromStop ? flat.startNearGap : flat.stopNearGap;
            std::vector<double> pieceHeights = calculate_end_piece_heights(localThickness, nearGap ? edgeCellWidth : pieceEdge);
            if (pieceHeights.empty()) {
                pieceHeights = {localThickness};
            }
            double bottom = -localThickness / 2;
            for (double height : pieceHeights) {
                centres.push_back(partLeft + partWidth / 2);
                widths.push_back(partWidth);
                lengthRatios.push_back(flat.cellLengthRatios[column]);
                offsets.push_back(bottom + height / 2);
                heights.push_back(height);
                screened.push_back(false);
                bottom += height;
            }
        }
    }
    flat.cellCentres = std::move(centres);
    flat.cellWidths = std::move(widths);
    flat.cellLengthRatios = std::move(lengthRatios);
    flat.cellOffsets = std::move(offsets);
    flat.cellHeights = std::move(heights);
    flat.cellScreened = std::move(screened);
    flat.cellArea = 0;
    for (size_t cell = 0; cell < flat.cellWidths.size(); ++cell) {
        flat.cellArea += flat.cellWidths[cell] * flat.cellHeights[cell];
    }
}

std::vector<double> FlatTurnCells::refine_cell_widths_near_gaps(const std::vector<double>& cellWidths, double start, double across, bool wideAlongX,
                                                                double thickness, const std::vector<GapMouth>& mouths) {
    if (mouths.empty()) {
        return cellWidths;
    }
    // Distance from the nearest mouth to the nearest point of the piece [begin, begin + width] of the conductor's axis.
    auto piece_distance = [&](double begin, double width) {
        double distance = std::numeric_limits<double>::max();
        for (const auto& mouth : mouths) {
            const double x = wideAlongX ? std::clamp(mouth.x, begin, begin + width) : across;
            const double y = wideAlongX ? across : std::clamp(0.5 * (mouth.y0 + mouth.y1), begin, begin + width);
            const double dy = y < mouth.y0 ? mouth.y0 - y : (y > mouth.y1 ? y - mouth.y1 : 0.0);
            distance = std::min(distance, std::hypot(x - mouth.x, dy));
        }
        return distance;
    };
    std::vector<double> refined;
    std::function<void(double, double)> cut = [&](double begin, double width) {
        // A piece stops at gapRefinementMinimumInThicknesses or at its distance from the mouth, whichever is larger, so no
        // piece is under a quarter of a thickness.
        if (width <= std::max(gapRefinementMinimumInThicknesses * thickness, gapRefinementInDistances * piece_distance(begin, width)) * (1 + 1e-9)) {
            refined.push_back(width);
            return;
        }
        cut(begin, width / 2);
        cut(begin + width / 2, width / 2);
    };
    double edge = start;
    for (double cellWidth : cellWidths) {
        cut(edge, cellWidth);
        edge += cellWidth;
    }
    return refined;
}

namespace {
thread_local size_t parallelCurrentSplitFrequencySearches = 0;
}

size_t ParallelCurrentSplit::get_frequency_searches() {
    return parallelCurrentSplitFrequencySearches;
}

std::optional<size_t> ParallelCurrentSplit::find_frequency_index(double frequency) const {
    ++parallelCurrentSplitFrequencySearches;
    for (size_t index = 0; index < frequencies.size(); ++index) {
        if (std::abs(frequencies[index] - frequency) <= 1e-9 * frequency) {
            return index;
        }
        for (double listed : listedFrequenciesPerFrequency.at(index)) {
            if (std::abs(listed - frequency) <= 1e-9 * frequency) {
                return index;
            }
        }
    }
    return std::nullopt;
}

size_t ParallelCurrentSplit::frequency_index(double frequency) const {
    auto index = find_frequency_index(frequency);
    if (!index) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Parallel current split: no split was solved at " + std::to_string(frequency) + " Hz");
    }
    return index.value();
}

const std::vector<FlatTurnCells>& ParallelCurrentSplit::flat_turns_at(size_t frequencyIndex) const {
    if (frequencyIndex >= geometryPerFrequency.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Parallel current split: no cut of the flat turns for solved frequency " + std::to_string(frequencyIndex) +
                                   " of " + std::to_string(geometryPerFrequency.size()));
    }
    return flatTurnsPerGeometry.at(geometryPerFrequency[frequencyIndex]);
}

const std::vector<FlatTurnCells>& ParallelCurrentSplit::single_flat_turns() const {
    if (flatTurnsPerGeometry.size() != 1) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Parallel current split: " + std::to_string(flatTurnsPerGeometry.size()) +
                                   " cuts of the flat turns where one was expected");
    }
    return flatTurnsPerGeometry.front();
}

ParallelCurrentSplit ParallelCurrentSplit::restricted_to_geometry(size_t geometry) const {
    if (geometry >= flatTurnsPerGeometry.size()) {
        throw CalculationException(ErrorCode::CALCULATION_ERROR, "Parallel current split: no cut " + std::to_string(geometry) + " of the flat turns");
    }
    ParallelCurrentSplit restricted;
    restricted.model = model;
    restricted.solvedAtAmbient = solvedAtAmbient;
    restricted.flatTurnsPerGeometry = {flatTurnsPerGeometry[geometry]};
    restricted.flatTurnPerTurn = flatTurnPerTurn;
    restricted.returnFlatTurnPerTurn = returnFlatTurnPerTurn;
    restricted.strandPerTurn = strandPerTurn;
    restricted.windingPerStrand = windingPerStrand;
    for (size_t index = 0; index < frequencies.size(); ++index) {
        if (geometryPerFrequency.at(index) != geometry) {
            continue;
        }
        restricted.frequencies.push_back(frequencies[index]);
        restricted.geometryPerFrequency.push_back(0);
        restricted.listedFrequenciesPerFrequency.push_back(listedFrequenciesPerFrequency.at(index));
        restricted.currentPerTurnPerFrequency.push_back(currentPerTurnPerFrequency.at(index));
        restricted.currentPerWindingPerFrequency.push_back(currentPerWindingPerFrequency.at(index));
        restricted.zeroHarmonicPerWindingPerFrequency.push_back(zeroHarmonicPerWindingPerFrequency.at(index));
        restricted.cellCurrentPerFrequency.push_back(cellCurrentPerFrequency.at(index));
        restricted.cellFieldPerFrequency.push_back(cellFieldPerFrequency.at(index));
        restricted.cellReactionPerFrequency.push_back(cellReactionPerFrequency.at(index));
        if (!slotPieceCurrentFromCellsPerFrequency.empty()) {
            restricted.slotPieceCurrentFromCellsPerFrequency.push_back(slotPieceCurrentFromCellsPerFrequency.at(index));
        }
    }
    return restricted;
}

ParallelCurrentSplitModel MagneticField::parallel_current_split_model(const Magnetic& magnetic) {
    auto core = magnetic.get_core();
    if (!core.get_processed_description()) {
        core.process_data();
    }
    if (core.get_shape_family() == CoreShapeFamily::T) {
        return ParallelCurrentSplitModel::RING_IMPEDANCE;  // the ring's own frame: its Kelvin images per region (ABT #1767)
    }
    if (core.get_processed_description()->get_winding_windows().size() != 1) {
        // ABT #2267: the neutral window frame per window of a multi-window core, each crossing a conductor of its own.
        return ParallelCurrentSplitModel::NEUTRAL_WINDOW_IMPEDANCE;
    }
    const auto turnsDescription = magnetic.get_coil().get_turns_description();  // a copy: never bind into a temporary
    if (turnsDescription) {
        for (const auto& turn : turnsDescription.value()) {
            if (turn.get_additional_coordinates()) {
                return ParallelCurrentSplitModel::RESISTIVE;  // a turn crossing the section twice has no frame yet (ABT #1769)
            }
        }
    }
    return ParallelCurrentSplitModel::NEUTRAL_WINDOW_IMPEDANCE;
}

namespace {
// The harmonic frequencies (> 0) the parallel current split resolves: the harmonics the field step meshes
// (CoilMesher::get_common_harmonic_frequencies), which are the skin model's too: all come from
// get_winding_loss_harmonic_frequencies (ABT #3279), so every band of width cells cut from them holds a harmonic the field
// step evaluates.
std::vector<double> split_resolved_harmonic_frequencies(const Coil& coil, const OperatingPoint& operatingPoint, double tolerance) {
    std::vector<double> resolved;
    for (double frequency : CoilMesher::get_common_harmonic_frequencies(coil, operatingPoint, tolerance)) {
        if (frequency > 0) {
            resolved.push_back(frequency);
        }
    }
    return resolved;
}
}  // namespace

std::optional<ParallelCurrentSplit> MagneticField::calculate_parallel_current_split(Magnetic magnetic, OperatingPoint operatingPoint, double temperature,
                                                                                   std::optional<std::vector<int8_t>> customCurrentDirectionPerWinding,
                                                                                   std::optional<std::vector<bool>> resolveFlatTurnsPerWinding,
                                                                                   std::optional<ParallelCurrentSplitModel> requestedModel) {
    const bool anyFlatTurnsRequested = resolveFlatTurnsPerWinding &&
        std::find(resolveFlatTurnsPerWinding->begin(), resolveFlatTurnsPerWinding->end(), true) != resolveFlatTurnsPerWinding->end();
    if (!anyFlatTurnsRequested) {
        return calculate_parallel_current_split_in_band(magnetic, operatingPoint, temperature, customCurrentDirectionPerWinding, resolveFlatTurnsPerWinding,
                                                        requestedModel, std::nullopt);
    }
    // ABT #2594: the flat turns' cells are cut per band of harmonics (FlatTurnCells::harmonicBandRatio), each band's
    // harmonics solved on its own cells. The bands are made from the harmonics that carry current; one that carries none
    // (its split is zero, whatever the cells) falls in the band its frequency lies in.
    const auto& excitations = operatingPoint.get_excitations_per_winding();
    std::vector<Harmonics> harmonicsPerWinding;
    for (const auto& excitation : excitations) {
        auto current = excitation.get_current();
        if (!current || !current->get_harmonics()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Parallel current split: a winding's current has no harmonics");
        }
        harmonicsPerWinding.push_back(current->get_harmonics().value());
    }
    const auto resolved = split_resolved_harmonic_frequencies(magnetic.get_coil(), operatingPoint, Settings::GetInstance().get_winding_losses_harmonic_tolerance());
    std::vector<double> carrying;
    for (double frequency : resolved) {
        for (const auto& harmonics : harmonicsPerWinding) {
            const auto& frequencies = harmonics.get_frequencies();
            const auto& amplitudes = harmonics.get_amplitudes();
            bool found = false;
            for (size_t index = 0; index < frequencies.size() && index < amplitudes.size(); ++index) {
                if (frequencies[index] == frequency && amplitudes[index] != 0) {
                    found = true;
                    break;
                }
            }
            if (found) {
                carrying.push_back(frequency);
                break;
            }
        }
    }
    std::sort(carrying.begin(), carrying.end());
    carrying.erase(std::unique(carrying.begin(), carrying.end()), carrying.end());
    std::vector<std::pair<double, double>> bands;  // lowest and highest carrying harmonic of each band
    for (double frequency : carrying) {
        if (bands.empty() || frequency > bands.back().first * FlatTurnCells::harmonicBandRatio * (1 + 1e-12)) {
            bands.push_back({frequency, frequency});
        }
        else {
            bands.back().second = frequency;
        }
    }
    // Each band is cut for the geometric mean of its own lowest and highest harmonic.
    std::vector<double> cutPerBand;
    for (const auto& band : bands) {
        cutPerBand.push_back(std::sqrt(band.first * band.second));
    }
    // A band whose harmonics carry a negligible share of the AC loss is solved with the band below it, on that band's cut
    // (FlatTurnCells::negligibleBandLossRatio): each band costs one split solve on its own cells, whatever its share. The
    // share is weighed from the inputs before any solve: the band's squared current over every winding times the square root
    // of its cut frequency (a skin-limited conductor's loss per ampere squared). Without bands (no harmonic carries
    // current: a DC-only operating point) there is nothing to weigh.
    if (!bands.empty()) {
        std::vector<double> weightPerBand(bands.size(), 0);
        for (const auto& harmonics : harmonicsPerWinding) {
            const auto& frequencies = harmonics.get_frequencies();
            const auto& amplitudes = harmonics.get_amplitudes();
            for (size_t index = 0; index < frequencies.size() && index < amplitudes.size(); ++index) {
                for (size_t bandIndex = 0; bandIndex < bands.size(); ++bandIndex) {
                    if (frequencies[index] >= bands[bandIndex].first && frequencies[index] <= bands[bandIndex].second) {
                        weightPerBand[bandIndex] += amplitudes[index] * amplitudes[index] * std::sqrt(cutPerBand[bandIndex]);
                        break;
                    }
                }
            }
        }
        const double heaviest = *std::max_element(weightPerBand.begin(), weightPerBand.end());
        if (!(heaviest > 0)) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: bands of harmonics carry current, yet none weighs any loss");
        }
        std::vector<std::pair<double, double>> kept;
        std::vector<double> keptCut;
        for (size_t bandIndex = 0; bandIndex < bands.size(); ++bandIndex) {
            if (!kept.empty() && weightPerBand[bandIndex] < FlatTurnCells::negligibleBandLossRatio * heaviest) {
                kept.back().second = bands[bandIndex].second;
                continue;
            }
            kept.push_back(bands[bandIndex]);
            keptCut.push_back(cutPerBand[bandIndex]);
        }
        bands = std::move(kept);
        cutPerBand = std::move(keptCut);
    }
    if (bands.empty()) {
        // No harmonic carries current: every split is zero and no cut changes a result. The cells are cut for the
        // excitations' highest frequency, as one band.
        double excitationFrequency = 0;
        for (const auto& excitation : excitations) {
            excitationFrequency = std::max(excitationFrequency, excitation.get_frequency());
        }
        if (!(excitationFrequency > 0)) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Width cells: the operating point has no positive excitation frequency");
        }
        return calculate_parallel_current_split_in_band(magnetic, operatingPoint, temperature, customCurrentDirectionPerWinding, resolveFlatTurnsPerWinding,
                                                        requestedModel, FlatCellBand{excitationFrequency, 0, std::numeric_limits<double>::infinity()});
    }
    // Each band is solved on its own: the first here, the others each on a thread of its own once the first has shown that
    // there are flat turns to cut (it also loads whatever the solve reads on first use), every thread with this one's
    // Settings and interpolation samples. Their matrices share one team of threads. The bands are then taken in order, as
    // one after the other: a band that threw throws where it would have.
    std::vector<std::optional<ParallelCurrentSplit>> splitPerBand(bands.size());
    std::vector<std::exception_ptr> thrownPerBand(bands.size());
    {
        const unsigned threads = SharedBuildTasks::available_threads();
        std::optional<SharedBuildTasks> team;
        if (threads > 1) {
            team.emplace(threads - 1);
        }
        const Settings settings = Settings::GetInstance();
        const size_t interpolationSamples = FlatTurnCells::frequencyInterpolationSamples;
        auto solve_band = [&](size_t bandIndex) {
            std::optional<SharedBuildTasks::Adoption> adoption;
            if (team) {
                adoption.emplace(team.value());
            }
            const FlatCellBand band{cutPerBand[bandIndex],
                                    bandIndex == 0 ? 0.0 : std::sqrt(bands[bandIndex - 1].second * bands[bandIndex].first),
                                    bandIndex + 1 == bands.size() ? std::numeric_limits<double>::infinity() : std::sqrt(bands[bandIndex].second * bands[bandIndex + 1].first)};
            try {
                splitPerBand[bandIndex] = calculate_parallel_current_split_in_band(magnetic, operatingPoint, temperature, customCurrentDirectionPerWinding,
                                                                                   resolveFlatTurnsPerWinding, requestedModel, band);
            }
            catch (...) {
                thrownPerBand[bandIndex] = std::current_exception();
            }
        };
        solve_band(0);
        const bool first_band_resolved = !thrownPerBand[0] && splitPerBand[0] && splitPerBand[0]->has_flat_turns();
        if (first_band_resolved && bands.size() > 1) {
            if (team) {
                std::vector<BandThreads::Job> bandJobs(bands.size());
                size_t startedBands = 2;
                auto wait_all = [&]() {
                    for (size_t bandIndex = 2; bandIndex < startedBands; ++bandIndex) {
                        BandThreads::instance().wait(bandJobs[bandIndex]);
                    }
                };
                try {
                    for (size_t bandIndex = 2; bandIndex < bands.size(); ++bandIndex) {
                        bandJobs[bandIndex].run = [&, bandIndex]() {
                            Settings::GetInstance() = settings;
                            FlatTurnCells::frequencyInterpolationSamples = interpolationSamples;
                            solve_band(bandIndex);
                        };
                        BandThreads::instance().start(bandJobs[bandIndex]);
                        startedBands = bandIndex + 1;
                    }
                }
                catch (...) {
                    wait_all();  // the bands started so far, before the exception leaves
                    throw;
                }
                solve_band(1);
                wait_all();
            }
            else {
                for (size_t bandIndex = 1; bandIndex < bands.size(); ++bandIndex) {
                    solve_band(bandIndex);
                }
            }
        }
    }
    std::optional<ParallelCurrentSplit> merged;
    for (size_t bandIndex = 0; bandIndex < bands.size(); ++bandIndex) {
        if (thrownPerBand[bandIndex]) {
            std::rethrow_exception(thrownPerBand[bandIndex]);
        }
        auto& split = splitPerBand[bandIndex];
        if (!split || !split->has_flat_turns()) {
            if (bandIndex != 0) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: a band of harmonics resolved no flat turns where the first did");
            }
            return split;  // no turn is resolved into cells: the split does not depend on the band
        }
        if (split->frequencies.empty()) {
            continue;
        }
        if (!merged) {
            merged = std::move(split);
            continue;
        }
        if (split->model != merged->model || split->flatTurnPerTurn != merged->flatTurnPerTurn || split->returnFlatTurnPerTurn != merged->returnFlatTurnPerTurn ||
            split->strandPerTurn != merged->strandPerTurn || split->windingPerStrand != merged->windingPerStrand ||
            split->slotPieceCurrentFromCellsPerFrequency.empty() != merged->slotPieceCurrentFromCellsPerFrequency.empty() ||
            split->flatTurnsPerGeometry.size() != 1 || split->flatTurnsPerGeometry.front().size() != merged->flatTurnsPerGeometry.front().size()) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: two bands of harmonics resolved different turns");
        }
        const size_t geometry = merged->flatTurnsPerGeometry.size();
        merged->flatTurnsPerGeometry.push_back(std::move(split->flatTurnsPerGeometry.front()));
        for (size_t index = 0; index < split->frequencies.size(); ++index) {
            if (!(split->frequencies[index] > merged->frequencies.back())) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: the bands' harmonics are not in frequency order");
            }
            merged->frequencies.push_back(split->frequencies[index]);
            merged->geometryPerFrequency.push_back(geometry);
        }
        auto append = [](auto& to, auto& from) { to.insert(to.end(), std::make_move_iterator(from.begin()), std::make_move_iterator(from.end())); };
        append(merged->listedFrequenciesPerFrequency, split->listedFrequenciesPerFrequency);
        append(merged->currentPerTurnPerFrequency, split->currentPerTurnPerFrequency);
        append(merged->currentPerWindingPerFrequency, split->currentPerWindingPerFrequency);
        append(merged->zeroHarmonicPerWindingPerFrequency, split->zeroHarmonicPerWindingPerFrequency);
        append(merged->cellCurrentPerFrequency, split->cellCurrentPerFrequency);
        append(merged->cellFieldPerFrequency, split->cellFieldPerFrequency);
        append(merged->cellReactionPerFrequency, split->cellReactionPerFrequency);
        append(merged->slotPieceCurrentFromCellsPerFrequency, split->slotPieceCurrentFromCellsPerFrequency);
    }
    if (!merged) {
        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: no band of harmonics solved a harmonic");
    }
    return merged;
}

std::optional<ParallelCurrentSplit> MagneticField::calculate_parallel_current_split_in_band(Magnetic magnetic, OperatingPoint operatingPoint, double temperature,
                                                                                           std::optional<std::vector<int8_t>> customCurrentDirectionPerWinding,
                                                                                           std::optional<std::vector<bool>> resolveFlatTurnsPerWinding,
                                                                                           std::optional<ParallelCurrentSplitModel> requestedModel,
                                                                                           const std::optional<FlatCellBand>& band) {
    if (requestedModel && requestedModel.value() != ParallelCurrentSplitModel::EQUAL) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Parallel current split: only the EQUAL model can be requested; the others follow the geometry");
    }
    auto& coil = magnetic.get_mutable_coil();
    const size_t numberWindings = coil.get_functional_description().size();
    bool anyParallels = false;
    for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
        if (coil.get_number_parallels(windingIndex) > 1) {
            anyParallels = true;
        }
    }
    if (resolveFlatTurnsPerWinding && resolveFlatTurnsPerWinding->size() != numberWindings) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Parallel current split: " + std::to_string(resolveFlatTurnsPerWinding->size()) +
                                    " flat-turn flags for " + std::to_string(numberWindings) + " windings");
    }
    const bool anyFlatTurnsRequested = resolveFlatTurnsPerWinding &&
        std::find(resolveFlatTurnsPerWinding->begin(), resolveFlatTurnsPerWinding->end(), true) != resolveFlatTurnsPerWinding->end();
    if (!anyParallels && !anyFlatTurnsRequested) {
        return std::nullopt;
    }
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("Parallel current split: the coil has no turns description");
    }
    // Two turns at one position have no mutual flux to compute (the ring of one passes through the other): say which
    // turns, rather than the ring kernel's arithmetic (ABT #2478).
    coil.check_no_coincident_turns();
    const auto coilTurns = coil.get_turns_description().value();
    auto core = magnetic.get_core();
    if (!core.get_processed_description()) {
        core.process_data();
    }
    if (!core.is_gap_processed()) {
        core.process_gap_or_throw();
    }
    magnetic.set_core(core);

    // ABT #1759 (Alf 2026-10-11): the strand impedance needs a frame for the core's reply: the neutral window frame (image
    // lattice + MMF_BOUNDARY wall sources) or a toroid's ring frame (its Kelvin images per region). Geometries without one
    // split by the explicit RESISTIVE model (see ParallelCurrentSplitModel).
    ParallelCurrentSplit split;
    split.solvedAtAmbient = temperature == operatingPoint.get_conditions().get_ambient_temperature();
    // ABT #3578: EQUAL with flat turns to resolve keeps the parallels equal and solves the cells in the geometry's frame.
    split.equalParallels = requestedModel && anyFlatTurnsRequested;
    split.model = requestedModel && !anyFlatTurnsRequested ? requestedModel.value() : parallel_current_split_model(magnetic);
    if (split.equalParallels && split.model != ParallelCurrentSplitModel::NEUTRAL_WINDOW_IMPEDANCE && split.model != ParallelCurrentSplitModel::RING_IMPEDANCE) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Parallel current split: flat turns are resolved only in an impedance frame, and this geometry's split is " +
                                    std::string(magic_enum::enum_name(split.model)));
    }
    const bool ringModel = split.model == ParallelCurrentSplitModel::RING_IMPEDANCE;
    const bool impedanceModel = split.model == ParallelCurrentSplitModel::NEUTRAL_WINDOW_IMPEDANCE || ringModel;
    const auto toroidRegions = ToroidRegions::of(core);
    // A multi-window core in the neutral window frame (ABT #2267): every crossing of a turn is a conductor of its own, as
    // on a toroid's ring, and the walls of each window answer each winding's current.
    const bool multiWindowFrame = impedanceModel && !ringModel && !toroidRegions.windows.empty();

    auto& settings = Settings::GetInstance();
    // The MMF_BOUNDARY construction: complete, neutral cells, conductors and wall sources imaged identically.
    std::optional<SettingsGuard<bool>> completeCellsGuard;
    std::optional<SettingsGuard<bool>> neutralCellsGuard;
    if (impedanceModel) {
        if (settings.get_magnetic_field_mirroring_dimension() < 1) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Parallel current split: needs the core image lattice (mirroring dimension >= 1)");
        }
    }
    if (impedanceModel && !ringModel) {
        completeCellsGuard.emplace(settings, &Settings::get_magnetic_field_mirroring_complete_cells, &Settings::set_magnetic_field_mirroring_complete_cells, true);
        neutralCellsGuard.emplace(settings, &Settings::get_magnetic_field_mirroring_neutral_cells, &Settings::set_magnetic_field_mirroring_neutral_cells, true);
    }

    // RING_IMPEDANCE (and a multi-window core's frame, ABT #2267): each crossing of a turn is a conductor of its own, over
    // its half of the turn length (see ParallelCurrentSplitModel). From here on a "turn" of the split is such a conductor;
    // the per-turn outputs are mapped back to the coil's turns at the end. In every other model the conductors are the
    // coil's turns.
    std::vector<Turn> turns;
    std::vector<size_t> coilTurnPerTurn;
    std::vector<size_t> crossingPerTurn;
    std::vector<double> crossingSignPerTurn;
    for (size_t coilTurnIndex = 0; coilTurnIndex < coilTurns.size(); ++coilTurnIndex) {
        const auto& coilTurn = coilTurns[coilTurnIndex];
        const auto returnCrossings = coilTurn.get_additional_coordinates();  // a copy: never bind into a temporary
        if (!(ringModel || multiWindowFrame) || !returnCrossings) {
            turns.push_back(coilTurn);
            coilTurnPerTurn.push_back(coilTurnIndex);
            crossingPerTurn.push_back(0);
            crossingSignPerTurn.push_back(1.0);
            continue;
        }
        if (returnCrossings->size() != 1 || returnCrossings->front().size() < 2) {
            throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION, "Parallel current split: turn " + coilTurn.get_name() + " has " +
                                        std::to_string(returnCrossings->size()) + " return crossings; a turn round one leg or a toroid's ring has one");
        }
        Turn boreCrossing = coilTurn;
        boreCrossing.set_additional_coordinates(std::nullopt);
        boreCrossing.set_length(coilTurn.get_length() / 2);
        Turn returnCrossing = boreCrossing;
        returnCrossing.set_coordinates(std::vector<double>{returnCrossings->front()[0], returnCrossings->front()[1]});
        turns.push_back(boreCrossing);
        coilTurnPerTurn.push_back(coilTurnIndex);
        crossingPerTurn.push_back(0);
        crossingSignPerTurn.push_back(1.0);
        turns.push_back(returnCrossing);
        coilTurnPerTurn.push_back(coilTurnIndex);
        crossingPerTurn.push_back(1);
        crossingSignPerTurn.push_back(-1.0);
    }

    auto wires = coil.get_wires();
    std::vector<int8_t> directionPerWinding = customCurrentDirectionPerWinding ? customCurrentDirectionPerWinding.value() :
                                                                                 CoilMesher::calculate_current_direction_per_winding(magnetic, operatingPoint);
    if (directionPerWinding.size() != numberWindings) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Parallel current split: " + std::to_string(directionPerWinding.size()) +
                                    " current directions for " + std::to_string(numberWindings) + " windings");
    }

    // Strands: one per (winding, parallel).
    std::map<std::pair<size_t, int64_t>, size_t> strandIndex;
    std::vector<size_t> windingPerTurn(turns.size());
    split.strandPerTurn.resize(turns.size());
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        size_t windingIndex = coil.get_winding_index_by_name(turns[turnIndex].get_winding());
        windingPerTurn[turnIndex] = windingIndex;
        auto key = std::make_pair(windingIndex, turns[turnIndex].get_parallel());
        auto found = strandIndex.find(key);
        if (found == strandIndex.end()) {
            found = strandIndex.emplace(key, split.windingPerStrand.size()).first;
            split.windingPerStrand.push_back(windingIndex);
        }
        split.strandPerTurn[turnIndex] = found->second;
    }
    const size_t numberStrands = split.windingPerStrand.size();
    // Each conductor's field-frame direction: its winding's, reversed on a toroid's return crossing.
    std::vector<double> directionPerTurn(turns.size());
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        directionPerTurn[turnIndex] = directionPerWinding[windingPerTurn[turnIndex]] * crossingSignPerTurn[turnIndex];
    }

    // The flat turns resolved across their width (FlatTurnCells): only in the neutral window frame, whose images and wall
    // sources the cells and their face sheets are imaged in.
    split.flatTurnPerTurn.assign(turns.size(), std::nullopt);
    std::vector<FlatTurnCells> flatTurnsOfBand;
    // The gap mouths the cells are cut finer beside (FlatTurnCells::refine_cell_widths_near_gaps): both faces of every gap.
    std::vector<FlatTurnCells::GapMouth> gapMouths;
    if (impedanceModel && !ringModel && resolveFlatTurnsPerWinding) {
        for (const auto& gap : magnetic.get_core().get_functional_description().get_gapping()) {
            if (!gap.get_coordinates() || !gap.get_section_dimensions()) {
                throw CoreNotProcessedException("Width cells: a gap of the core has no coordinates or section dimensions");
            }
            const double gapX = gap.get_coordinates().value()[0];
            const double gapY = gap.get_coordinates().value()[1];
            const double halfWidth = gap.get_section_dimensions().value()[0] / 2;
            for (double faceX : {gapX - halfWidth, gapX + halfWidth}) {
                gapMouths.push_back({faceX, gapY - gap.get_length() / 2, gapY + gap.get_length() / 2});
            }
        }
    }
    // Only a winding flagged for width cells is cut: with every flag off there is nothing to cut and no band is named.
    if (impedanceModel && anyFlatTurnsRequested) {
        // The frequency the cells are cut for: the band's (calculate_cell_widths, FlatTurnCells::harmonicBandRatio).
        if (!band) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the flat turns are resolved, but no band of harmonics names the frequency to cut their cells for");
        }
        const double cutFrequency = band->cutFrequency;
        if (!(cutFrequency > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the cells are to be cut for a frequency of " + std::to_string(cutFrequency) + " Hz");
        }
        const bool toroidalCoil = magnetic.get_mutable_coil().resolve_bobbin().get_winding_window_shape() == WindingWindowShape::ROUND;
        std::map<std::string, double> columnAxisPerSection;
        for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
            const size_t windingIndex = windingPerTurn[turnIndex];
            if (!resolveFlatTurnsPerWinding->at(windingIndex)) {
                continue;
            }
            const auto& wire = wires[windingIndex];
            if (wire.get_type() != WireType::RECTANGULAR && wire.get_type() != WireType::PLANAR && wire.get_type() != WireType::FOIL) {
                continue;
            }
            if (!wire.get_conducting_width() || !wire.get_conducting_height()) {
                throw InvalidInputException(ErrorCode::MISSING_DATA, "Width cells: the wire of turn " + turns[turnIndex].get_name() + " has no conducting width or height");
            }
            double width = resolve_dimensional_values(wire.get_conducting_width().value());
            double height = resolve_dimensional_values(wire.get_conducting_height().value());
            const double rotation = turns[turnIndex].get_rotation().value_or(0.0);
            // A toroid's turn lies radially at its rotation: its cells are cut in that frame. In a window the quarter
            // turns are folded into which axis is wide.
            if (!ringModel) {
                const double quarterTurns = rotation / 90.0;
                if (std::abs(quarterTurns - std::round(quarterTurns)) > 1e-9) {
                    throw NotImplementedException("Width cells: turn " + turns[turnIndex].get_name() + " is rotated " + std::to_string(rotation) +
                                                  " degrees; only axis-aligned flat conductors are resolved");
                }
                if (static_cast<int64_t>(std::llround(quarterTurns)) % 2 != 0) {
                    std::swap(width, height);
                }
            }
            const double wide = std::max(width, height);
            const double thin = std::min(width, height);
            if (wide < FlatTurnCells::minimumAspectRatio * thin) {
                continue;
            }
            FlatTurnCells flat;
            flat.turnIndex = turnIndex;
            flat.crossing = crossingPerTurn[turnIndex];
            flat.angle = ringModel ? rotation / 180 * std::numbers::pi : 0.0;
            flat.wideAlongX = width >= height;
            flat.thickness = thin;
            flat.width = wide;
            // A rectangular wire's ends are rounded with its edgeRadius. Without one it is sharp-edged, as foil and planar
            // conductors are (Alf 2026-11-25: a missing edgeRadius means sharp corners). No rectangle has a corner wider than
            // half its thickness: such a radius is bad data and throws (MAS carried 46 of them, t/2 rounded up, ABT #2528).
            if (wire.get_type() == WireType::RECTANGULAR && wire.get_edge_radius()) {
                flat.edgeRadius = resolve_dimensional_values(wire.get_edge_radius().value());
                if (!(flat.edgeRadius >= 0) || flat.edgeRadius > thin / 2 * (1 + 1e-9)) {
                    throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: the wire of turn " + turns[turnIndex].get_name() + " has an edge radius of " +
                                                std::to_string(flat.edgeRadius * 1e3) + " mm, more than half its conducting thickness of " +
                                                std::to_string(thin * 1e3) + " mm");
                }
                flat.edgeRadius = std::min(flat.edgeRadius, thin / 2);  // within rounding of t/2
            }
            flat.centreX = turns[turnIndex].get_coordinates()[0];
            flat.centreY = turns[turnIndex].get_coordinates()[1];
            // The edge cells resolve a quarter of the skin depth at the band's frequency when that is under a thickness
            // (calculate_cell_widths). The skin depth is the one at ambient at every temperature: the cells are geometry, so the
            // solves of a heating winding (ABT #3998) keep the operators of the first one (ABT #4191).
            const double cutTemperature = operatingPoint.get_conditions().get_ambient_temperature();
            const double edgeCellWidth = std::min(thin, WindingSkinEffectLosses::calculate_skin_depth(wire, cutFrequency, cutTemperature) / 4);
            flat.cellWidths = FlatTurnCells::calculate_cell_widths(wide, thin, edgeCellWidth);
            const double alongCentre = flat.along(flat.centreX, flat.centreY);
            if (!ringModel) {
                flat.cellWidths = FlatTurnCells::refine_cell_widths_near_gaps(flat.cellWidths, alongCentre - wide / 2,
                                                                             flat.wideAlongX ? flat.centreY : flat.centreX, flat.wideAlongX, thin, gapMouths);
            }
            // An end within gapEndFinePiecesInThicknesses thicknesses of a gap mouth keeps the finer pieces (the fringing
            // field concentrates its current there).
            if (!ringModel) {
                const double across = flat.wideAlongX ? flat.centreY : flat.centreX;
                auto near_gap = [&](double endAlong) {
                    const double px = flat.wideAlongX ? endAlong : across;
                    const double py = flat.wideAlongX ? across : endAlong;
                    for (const auto& mouth : gapMouths) {
                        const double dy = py < mouth.y0 ? mouth.y0 - py : (py > mouth.y1 ? py - mouth.y1 : 0.0);
                        if (std::hypot(px - mouth.x, dy) < FlatTurnCells::gapEndFinePiecesInThicknesses * thin) {
                            return true;
                        }
                    }
                    return false;
                };
                flat.startNearGap = near_gap(alongCentre - wide / 2);
                flat.stopNearGap = near_gap(alongCentre + wide / 2);
            }
            double edge = alongCentre - wide / 2;
            for (double cellWidth : flat.cellWidths) {
                flat.cellCentres.push_back(edge + cellWidth / 2);
                edge += cellWidth;
            }
            // Every cell over its own length (FlatTurnCells::cellLengthRatios), from the coil's whole loop (a crossing of the
            // split runs over its share of it).
            const auto& coilTurn = coilTurns[coilTurnPerTurn[turnIndex]];
            const double turnLength = coilTurn.get_length();
            if (turnLength == 0 || toroidalCoil) {
                flat.conductorLengthRatio = 1;
                flat.cellLengthRatios.assign(flat.cellWidths.size(), 1.0);
            }
            else {
                flat.conductorLengthRatio = WindingOhmicLosses::calculate_turn_conductor_length(coilTurn, wire, false) / turnLength;
                if (flat.wideAlongX) {
                    // Outwards = away from the axis of the column the turn is wound round, on this crossing's side of it.
                    if (!turns[turnIndex].get_section()) {
                        throw CoilNotProcessedException("Width cells: turn " + turns[turnIndex].get_name() + " names no section to find its column by");
                    }
                    const std::string sectionName = turns[turnIndex].get_section().value();
                    auto frame = columnAxisPerSection.find(sectionName);
                    if (frame == columnAxisPerSection.end()) {
                        frame = columnAxisPerSection.emplace(sectionName, magnetic.get_mutable_coil().get_wound_column_frame_for_section(sectionName).axisX).first;
                    }
                    const double outwards = flat.centreX >= frame->second ? 1.0 : -1.0;
                    double cellEdge = alongCentre - wide / 2;
                    for (double cellWidth : flat.cellWidths) {
                        const double first = outwards * (cellEdge - alongCentre);
                        const double second = outwards * (cellEdge + cellWidth - alongCentre);
                        flat.cellLengthRatios.push_back(WindingOhmicLosses::calculate_band_length(turnLength, std::min(first, second), std::max(first, second)) / turnLength);
                        cellEdge += cellWidth;
                    }
                }
                else {
                    flat.cellLengthRatios.assign(flat.cellWidths.size(), flat.conductorLengthRatio);
                }
            }
            FlatTurnCells::cut_end_cells_into_pieces(flat, edgeCellWidth);
            split.flatTurnPerTurn[turnIndex] = flatTurnsOfBand.size();
            flatTurnsOfBand.push_back(std::move(flat));
        }
    }
    if (!anyParallels && flatTurnsOfBand.empty()) {
        return std::nullopt;
    }
    if (flatTurnsOfBand.empty()) {
        split.flatTurnPerTurn.clear();
    }

    // Strand inductance: the neutral window frame's, or none for the RESISTIVE model (its strands split by resistance).
    // With width cells the split is solved over the elements, never from this matrix: its sums over every pair of turns are
    // left out (ABT #4191).
    const bool strandSystem = flatTurnsOfBand.empty();
    Eigen::MatrixXd strandInductance = Eigen::MatrixXd::Zero(numberStrands, numberStrands);
    // Each crossing's section and its core images (the CENTER mesher's lattice and image factors), and the wall sources.
    std::vector<SplitSection> sectionPerTurn(turns.size());
    std::vector<std::vector<std::pair<SplitSection, double>>> sourcesPerTurn(turns.size());
    std::vector<std::vector<char>> imageFlagsPerTurn(turns.size());  // per source of sourcesPerTurn: an image (not the conductor)
    std::vector<WindowWallSheet> sheets;
    // Multi-window frame (ABT #2267): each window's walls answer each winding's current. A winding's current is read from
    // its conductors in its reference window (where its walls return the most), so the walls stay linear in the strand
    // and cell currents: per conductor, the winding whose walls its current sets (if it lies in that window), and per
    // winding the walls' scale (one over what they return there per ampere).
    std::vector<std::optional<size_t>> windowPerTurn;
    std::vector<std::optional<size_t>> wallGroupPerTurn;
    std::vector<double> wallScalePerWinding;
    auto sheet_section = [](const WindowWallSheet& sheet) {
        SplitSection source;
        source.x = 0.5 * (sheet.start[0] + sheet.end[0]);
        source.y = 0.5 * (sheet.start[1] + sheet.end[1]);
        source.halfWidth = 0.5 * std::abs(sheet.end[0] - sheet.start[0]);
        source.halfHeight = 0.5 * std::abs(sheet.end[1] - sheet.start[1]);
        if (source.halfWidth != 0 && source.halfHeight != 0) {
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Parallel current split: a window-wall sheet is not axis-aligned");
        }
        return source;
    };
    if (impedanceModel) {
        CoilMesherCenterModel mesher;
        mesher.axisymmetricWindow = settings.get_magnetic_field_mirroring_neutral_cells() && AxisymmetricWindow::applies(core, magnetic.get_coil());
        for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
            const auto& turn = turns[turnIndex];
            auto& wire = wires[windingPerTurn[turnIndex]];
            SplitSection section;
            if (wire.get_type() == WireType::ROUND) {
                if (!wire.get_conducting_diameter()) {
                    throw InvalidInputException(ErrorCode::MISSING_DATA, "Parallel current split: round wire of turn " + turn.get_name() + " has no conducting diameter");
                }
                section.round = true;
                section.radius = resolve_dimensional_values(wire.get_conducting_diameter().value()) / 2;
            }
            else if (wire.get_type() == WireType::LITZ) {
                // The bundle carries the strand current spread over its envelope.
                section.round = true;
                section.radius = wire.get_maximum_outer_width() / 2;
            }
            else {
                if (!wire.get_conducting_width() || !wire.get_conducting_height()) {
                    throw InvalidInputException(ErrorCode::MISSING_DATA, "Parallel current split: the wire of turn " + turn.get_name() + " has no conducting width or height");
                }
                double width = resolve_dimensional_values(wire.get_conducting_width().value());
                double height = resolve_dimensional_values(wire.get_conducting_height().value());
                double rotation = turn.get_rotation().value_or(0.0);
                if (ringModel) {
                    // A toroid's turn lies radially at its rotation: the rectangle in that frame.
                    section.angle = rotation / 180 * std::numbers::pi;
                }
                else {
                    double quarterTurns = rotation / 90.0;
                    if (std::abs(quarterTurns - std::round(quarterTurns)) > 1e-9) {
                        throw NotImplementedException("Parallel current split: turn " + turn.get_name() + " is rotated " + std::to_string(rotation) +
                                                      " degrees; only axis-aligned rectangular sections are integrated");
                    }
                    if (static_cast<int64_t>(std::llround(quarterTurns)) % 2 != 0) {
                        std::swap(width, height);
                    }
                }
                section.halfWidth = width / 2;
                section.halfHeight = height / 2;
                if (!(section.halfWidth > 0) || !(section.halfHeight > 0)) {
                    throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Parallel current split: the wire of turn " + turn.get_name() + " has a zero conducting dimension");
                }
            }
            section.x = turn.get_coordinates()[0];
            section.y = turn.get_coordinates()[1];
            sectionPerTurn[turnIndex] = section;
            auto points = mesher.generate_mesh_inducing_turn(turn, wire, turnIndex, turn.get_length(), core);
            for (const auto& point : points) {
                SplitSection image = section;
                image.x = point.get_point()[0];
                image.y = point.get_point()[1];
                image.region = region_of_inducing_label(point.get_label()).first;
                image.window = window_of_label(point.get_label());
                sourcesPerTurn[turnIndex].push_back({image, point.get_value()});
                imageFlagsPerTurn[turnIndex].push_back(is_image_label(point.get_label()));
            }
        }

        // A round-post window (AxisymmetricWindow): the strands are rings. Turn t links, per unit current of turn t',
        // the flux of t' (its ring and plate images, exact at the section centres, with the sections' own mean
        // distance in place of the centres' for near pairs) plus that of the correction meeting the two cylinders, and
        // per ampere-turn of net MMF that of the wall sources. Every flux is read from one point of the post face, so
        // the flux the post carries -- linked by every turn alike, the magnetizing flux -- is left out.
        if (AxisymmetricWindow::applies(core, magnetic.get_coil())) {
            const auto window = AxisymmetricWindow::from_core(core);
            const double referenceRadius = window.post_radius();
            const double referenceHeight = window.bottom();
            const double mu0 = Constants().vacuumPermeability;
            auto flux_between = [&](const SplitSection& target, const SplitSection& source, bool self) {
                if (self) {
                    // A ring of section S about radius r: mu0 r (ln(8 r) - 2 - <ln|p - q|>_SS), the thin-ring limit.
                    return mu0 * target.x * (std::log(8 * target.x) - 2 - split_mean_log(target, target));
                }
                double flux = AxisymmetricWindow::ring_flux(source.x, source.y, target.x, target.y);
                const double centreDistance = std::hypot(target.x - source.x, target.y - source.y);
                if (centreDistance > 0) {
                    flux += mu0 * std::sqrt(target.x * source.x) * (std::log(centreDistance) - split_mean_log(target, source));
                }
                return flux;
            };
            std::vector<AxisymmetricWindow::Correction> correctionPerTurn(turns.size());
            for (size_t sourceIndex = 0; sourceIndex < turns.size(); ++sourceIndex) {
                auto mismatch = window.empty_mismatch();
                window.add_ring(mismatch, 1.0, sectionPerTurn[sourceIndex].x, sectionPerTurn[sourceIndex].y);
                correctionPerTurn[sourceIndex] = window.solve(mismatch);
            }
            const auto wallSources = window.wall_sources(CoilMesher::generate_window_wall_sheet_sources(magnetic, operatingPoint));
            const double wallReference = window.wall_flux(wallSources, referenceRadius, referenceHeight);
            std::vector<double> netDirectionPerStrand(numberStrands, 0.0);
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                netDirectionPerStrand[split.strandPerTurn[turnIndex]] += directionPerTurn[turnIndex];
            }
            for (size_t targetIndex = 0; strandSystem && targetIndex < turns.size(); ++targetIndex) {
                const auto& target = sectionPerTurn[targetIndex];
                const double targetDirection = directionPerTurn[targetIndex];
                const size_t targetStrand = split.strandPerTurn[targetIndex];
                const auto fluxBasis = window.flux_basis_between(target.x, target.y, referenceRadius, referenceHeight);
                for (size_t sourceIndex = 0; sourceIndex < turns.size(); ++sourceIndex) {
                    double linkage = 0;
                    for (const auto& [image, weight] : sourcesPerTurn[sourceIndex]) {
                        // The conductor itself (the mesher rebuilds its position through the frame: equal to rounding).
                        const bool self = sourceIndex == targetIndex && std::hypot(image.x - target.x, image.y - target.y) < 1e-9 * target.x;
                        linkage += weight * (flux_between(target, image, self) - AxisymmetricWindow::ring_flux(image.x, image.y, referenceRadius, referenceHeight));
                    }
                    linkage += AxisymmetricWindow::correction_flux(correctionPerTurn[sourceIndex], fluxBasis);
                    strandInductance(targetStrand, split.strandPerTurn[sourceIndex]) += targetDirection * directionPerTurn[sourceIndex] * linkage;
                }
                const double wallLinkage = window.wall_flux(wallSources, target.x, target.y) - wallReference;
                for (size_t strand = 0; strand < numberStrands; ++strand) {
                    strandInductance(targetStrand, strand) += targetDirection * wallLinkage * netDirectionPerStrand[strand];
                }
            }
        }
        else {
        // The wall sources per ampere-turn of net MMF (images included), and W_t.
        const double mu0Over2Pi = Constants().vacuumPermeability / (2 * std::numbers::pi);
        if (!ringModel) {
            sheets = CoilMesher::generate_window_wall_sheets(magnetic, operatingPoint);  // a ring has no window walls
        }
        if (multiWindowFrame) {
            const size_t numberWindows = toroidRegions.windows.size();
            std::vector<std::vector<double>> returned(numberWindows, std::vector<double>(numberWindings, 0.0));
            for (const auto& source : CoilMesher::generate_window_wall_sheet_sources(magnetic, operatingPoint)) {
                returned[source.window][source.winding.value()] -= source.current;
            }
            std::vector<std::optional<size_t>> referenceWindowPerWinding(numberWindings);
            wallScalePerWinding.assign(numberWindings, 0.0);
            for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                double largest = 0;
                for (size_t window = 0; window < numberWindows; ++window) {
                    if (std::abs(returned[window][windingIndex]) > largest) {
                        largest = std::abs(returned[window][windingIndex]);
                        referenceWindowPerWinding[windingIndex] = window;
                    }
                }
                if (referenceWindowPerWinding[windingIndex]) {
                    wallScalePerWinding[windingIndex] = 1 / returned[referenceWindowPerWinding[windingIndex].value()][windingIndex];
                }
            }
            windowPerTurn.assign(turns.size(), std::nullopt);
            wallGroupPerTurn.assign(turns.size(), std::nullopt);
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                windowPerTurn[turnIndex] = toroidRegions.window_at(sectionPerTurn[turnIndex].x, sectionPerTurn[turnIndex].y);
                const size_t windingIndex = windingPerTurn[turnIndex];
                if (windowPerTurn[turnIndex] && referenceWindowPerWinding[windingIndex] == windowPerTurn[turnIndex]) {
                    wallGroupPerTurn[turnIndex] = windingIndex;
                }
            }
        }
        std::vector<double> wallPotentialPerTurn(turns.size(), 0.0);
        if (multiWindowFrame) {
            // W_t per ampere of each winding: the sheets of t's window (none outside the core), and per strand its coefficient.
            std::vector<std::vector<double>> wallPotentialPerTurnPerWinding(turns.size(), std::vector<double>(numberWindings, 0.0));
            for (const auto& sheet : sheets) {
                const auto source = sheet_section(sheet);
                for (size_t turnIndex = 0; strandSystem && turnIndex < turns.size(); ++turnIndex) {
                    if (windowPerTurn[turnIndex] == sheet.window) {
                        wallPotentialPerTurnPerWinding[turnIndex][sheet.winding.value()] -= mu0Over2Pi * sheet.current * split_mean_log(sectionPerTurn[turnIndex], source);
                    }
                }
            }
            std::vector<double> wallCoefficientPerStrand(numberStrands, 0.0);
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                if (wallGroupPerTurn[turnIndex]) {
                    wallCoefficientPerStrand[split.strandPerTurn[turnIndex]] += directionPerTurn[turnIndex] * wallScalePerWinding[wallGroupPerTurn[turnIndex].value()];
                }
            }
            for (size_t targetIndex = 0; targetIndex < turns.size(); ++targetIndex) {
                const double targetFactor = turns[targetIndex].get_length() * directionPerTurn[targetIndex];
                const size_t targetStrand = split.strandPerTurn[targetIndex];
                for (size_t strand = 0; strand < numberStrands; ++strand) {
                    strandInductance(targetStrand, strand) += targetFactor * wallPotentialPerTurnPerWinding[targetIndex][split.windingPerStrand[strand]] * wallCoefficientPerStrand[strand];
                }
            }
        }
        const std::vector<WindowWallSheet> noSheets;
        for (const auto& sheet : multiWindowFrame ? noSheets : sheets) {
            SplitSection source;
            source.x = 0.5 * (sheet.start[0] + sheet.end[0]);
            source.y = 0.5 * (sheet.start[1] + sheet.end[1]);
            source.halfWidth = 0.5 * std::abs(sheet.end[0] - sheet.start[0]);
            source.halfHeight = 0.5 * std::abs(sheet.end[1] - sheet.start[1]);
            if (source.halfWidth != 0 && source.halfHeight != 0) {
                throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Parallel current split: a window-wall sheet is not axis-aligned");
            }
            for (size_t turnIndex = 0; strandSystem && turnIndex < turns.size(); ++turnIndex) {
                wallPotentialPerTurn[turnIndex] -= mu0Over2Pi * sheet.current * split_mean_log(sectionPerTurn[turnIndex], source);
            }
        }

        // Strand inductance (per strand, with the turn lengths).
        std::vector<double> netDirectionPerStrand(numberStrands, 0.0);
        for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
            netDirectionPerStrand[split.strandPerTurn[turnIndex]] += directionPerTurn[turnIndex];
        }
        for (size_t targetIndex = 0; strandSystem && targetIndex < turns.size(); ++targetIndex) {
            const double targetFactor = turns[targetIndex].get_length() * directionPerTurn[targetIndex];
            const size_t targetStrand = split.strandPerTurn[targetIndex];
            for (size_t sourceIndex = 0; sourceIndex < turns.size(); ++sourceIndex) {
                double potential = 0;
                for (const auto& [image, weight] : sourcesPerTurn[sourceIndex]) {
                    if (toroidRegions.reaches(image, sectionPerTurn[targetIndex].x, sectionPerTurn[targetIndex].y)) {
                        potential -= weight * split_mean_log(sectionPerTurn[targetIndex], image);
                    }
                }
                strandInductance(targetStrand, split.strandPerTurn[sourceIndex]) += targetFactor * directionPerTurn[sourceIndex] * mu0Over2Pi * potential;
            }
            for (size_t strand = 0; strand < numberStrands; ++strand) {
                strandInductance(targetStrand, strand) += targetFactor * wallPotentialPerTurn[targetIndex] * netDirectionPerStrand[strand];
            }
        }
        // ABT #2384: the gap slots' reply to each turn (SlotCorrection), linked by every turn: per piece, its sheets' mean
        // potential over the target, times the piece's current per ampere of the source.
        if (!ringModel && !multiWindowFrame) {
            if (const auto slotCorrection = SlotCorrection::of(magnetic)) {
                const size_t numberPieces = slotCorrection->number_pieces();
                std::vector<std::vector<double>> currentsPerTurn(turns.size());
                for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                    const auto& section = sectionPerTurn[turnIndex];
                    currentsPerTurn[turnIndex] = slotCorrection->currents_over_section(section.x, section.y, section.halfWidth, section.halfHeight, section.angle,
                                                                                       section.round, section.radius);
                }
                for (size_t targetIndex = 0; strandSystem && targetIndex < turns.size(); ++targetIndex) {
                    std::vector<double> potentialPerPiece(numberPieces, 0.0);
                    for (size_t piece = 0; piece < numberPieces; ++piece) {
                        for (const auto& sheet : slotCorrection->imagedSheetsPerPiece[piece]) {
                            potentialPerPiece[piece] -= sheet.current * split_mean_log(sectionPerTurn[targetIndex], sheet_section(sheet));
                        }
                    }
                    const double targetFactor = turns[targetIndex].get_length() * directionPerTurn[targetIndex];
                    const size_t targetStrand = split.strandPerTurn[targetIndex];
                    for (size_t sourceIndex = 0; sourceIndex < turns.size(); ++sourceIndex) {
                        double potential = 0;
                        for (size_t piece = 0; piece < numberPieces; ++piece) {
                            potential += potentialPerPiece[piece] * currentsPerTurn[sourceIndex][piece];
                        }
                        strandInductance(targetStrand, split.strandPerTurn[sourceIndex]) += targetFactor * directionPerTurn[sourceIndex] * mu0Over2Pi * potential;
                    }
                }
            }
        }
        }
    }
    // Per conductor of the split, its conductor's own length over its length (WindingOhmicLosses::
    // calculate_turn_conductor_length, taken on the coil's whole loop: a crossing runs over its share of it). 1 for a turn of
    // zero length, which has no loop and books nothing.
    const bool toroidalWindow = magnetic.get_mutable_coil().resolve_bobbin().get_winding_window_shape() == WindingWindowShape::ROUND;
    std::vector<double> conductorLengthRatioPerTurn(turns.size(), 1.0);
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        const auto& coilTurn = coilTurns[coilTurnPerTurn[turnIndex]];
        if (coilTurn.get_length() != 0) {
            conductorLengthRatioPerTurn[turnIndex] =
                WindingOhmicLosses::calculate_turn_conductor_length(coilTurn, wires[windingPerTurn[turnIndex]], toroidalWindow) / coilTurn.get_length();
        }
    }
    // Strand resistance.
    std::vector<double> strandResistance(numberStrands, 0.0);
    for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
        strandResistance[split.strandPerTurn[turnIndex]] += WindingOhmicLosses::calculate_dc_resistance(turns[turnIndex].get_length() * conductorLengthRatioPerTurn[turnIndex],
                                                                                                        wires[windingPerTurn[turnIndex]], temperature);
    }
    auto connectionResistance = WindingOhmicLosses::calculate_connection_resistance_per_winding_per_parallel(coil, temperature);
    std::vector<double> strandConnectionResistance(numberStrands, 0.0);
    for (const auto& [key, strand] : strandIndex) {
        strandConnectionResistance[strand] = connectionResistance.at(key.first).at(static_cast<size_t>(key.second));
        strandResistance[strand] += strandConnectionResistance[strand];
    }

    // THE SCREENED WIDTH-CELL MODEL (FlatTurnCells). The conductors are cut into elements: every cell of a resolved flat
    // turn, and every other turn whole. Each element e carries its own field-frame current J_e (the winding's direction
    // applied) and its own longitudinal field: per unit length, R'_e J_e + j omega <A>_e = E_t, the same E_t over every
    // element of a turn t (its cells are in parallel), with sum_(e in t) J_e = d_t I_s (its strand's current) and, per
    // strand, sum_(t in s) l_t d_t E_t + R_connection I_s = V_w. One element per turn is exactly the strand system below.
    // <A>_e is the mean over the element of the vector potential of every element and its images, of the wall sources
    // (per ampere-turn of the net sum_e J_e) and of the cells' face sheets.
    // A cell thicker than a skin depth reacts to the field H along its faces as the 1-D slab does: it carries the moment
    // -t H g, g = (s - tanh s) / s, s = (1 + j) t / (2 delta), which is a pair of face sheets carrying -/+ D, D = -g H w
    // in the kernels' sign convention (see flat_face_sign). H is the field along the cell's faces at its centre from every source but its own turn's face
    // sheets (their field inside the conductor is the slab's own screening, which the slab formula of the loss kernel
    // already holds); its images are kept, as for the turns. H is an unknown: H_c = sum J (fields of the elements and the
    // walls) + sum D (fields of the other turns' face sheets and every image).
    const bool flatCells = !flatTurnsOfBand.empty();
    struct SplitElement {
        size_t turnIndex;
        SplitSection section;
        std::vector<std::pair<SplitSection, double>> images;
        double resistancePerLength;
        std::optional<size_t> globalCell;
        RectangleFieldKernel kernel;
        bool rectangle;
        double filamentRadiusSquared;
        std::vector<bool> isImage;  // per image, for cells (the lattice's own position is the conductor)
    };
    std::vector<SplitElement> elements;
    std::vector<size_t> firstElementPerTurn(turns.size(), 0);
    std::vector<FlatCellSource> cellSources;
    size_t numberCells = 0;
    std::vector<double> cellWidth;
    std::vector<size_t> flatTurnPerCell;
    std::vector<size_t> cellIndexPerGlobalCell;  // each cell's index within its flat turn
    std::vector<char> cellHasSheets;  // per cell: its face sheets exist (an end piece has none, so its field feeds nothing)
    // The geometric operators of the cells: the mean potential over each element and the field along each cell's faces,
    // per unit current of every element and per unit D of every cell's face sheets. They depend on the geometry alone
    // (sections, images, walls), not on frequency or temperature. Each is a hierarchical matrix (far pairs of clusters in
    // low rank, to splitOperatorTolerance), so its memory and its product grow about as N log N rather than N^2; the
    // exact blocks of each turn with itself are kept dense for the preconditioner. A repeated call on the same design
    // (a frequency sweep, the loss-temperature loop) reuses them from a cache shared by every thread, keyed by every input they are
    // computed from and compared exactly; only operators of moderate size are kept, so a large design leaves no memory behind.
    struct SplitOperators {
        HierarchicalMatrix elementPotential;          // mu0 / (2 pi) x minus mean log of the images, per unit J_e'
        HierarchicalMatrix elementReactionPotential;  // per unit D of a cell's face sheets
        HierarchicalMatrix cellFieldPerElement;       // H along the faces at each cell, per unit J_e (walls apart)
        HierarchicalMatrix cellFieldPerReaction;      // per unit D of a cell's face sheets (own turn's sheets included)
        // The three cell operators above run over the cells with face sheets only (an end piece has none: its rows and
        // columns are zero), in this order of the cells' indices.
        std::vector<size_t> sheetCells;
        // The preconditioner's groups: turns that lie together (neighbours couple the most), with their elements and cells.
        // Per group, its exact blocks with itself, row-major: elements x elements, elements x cells, cells x elements,
        // cells x cells, in the order of the group's elements and cells.
        std::vector<std::vector<size_t>> elementsPerGroup;
        std::vector<std::vector<size_t>> cellsPerGroup;
        std::vector<std::vector<double>> potentialPerGroup;
        std::vector<std::vector<double>> reactionPotentialPerGroup;
        std::vector<std::vector<double>> fieldPerElementPerGroup;
        std::vector<std::vector<double>> fieldPerReactionPerGroup;
        size_t stored_values() const {
            size_t values = elementPotential.stored_values() + elementReactionPotential.stored_values() + cellFieldPerElement.stored_values() +
                            cellFieldPerReaction.stored_values();
            for (const auto* blocks : {&potentialPerGroup, &reactionPotentialPerGroup, &fieldPerElementPerGroup, &fieldPerReactionPerGroup}) {
                for (const auto& block : *blocks) {
                    values += block.size();
                }
            }
            return values;
        }
    };
    constexpr double splitOperatorTolerance = FlatTurnCells::operatorTolerance;
    constexpr double splitSolveTolerance = FlatTurnCells::operatorTolerance;  // the operators' own accuracy: a tighter solve buys nothing
    constexpr size_t splitSolveRestart = 300;
    constexpr size_t splitSolveMaximumIterations = 3000;
    // Harmonics solved together (at most): their GMRES runs share every product with the operators, which are read once for
    // all of them; each holds its own preconditioner meanwhile.
    constexpr size_t splitBatchHarmonics = 8;
    // Turns per group of the preconditioner (at most): grouped by position, by halving the set along its longer extent.
    constexpr size_t splitPreconditionerGroupTurns = 4;
    // One design's band (128 MB): a 38-turn rectangular toroid's 6,384 cells hold 10.9 M values, over the 64 MB this was.
    constexpr size_t maximumCachedOperatorValues = 16 * 1024 * 1024;
    // ABT #3691: the operators of the designs built last, shared by every thread of the process. One evaluation solves a
    // design's bands one after the other on one thread (and in WASM every band does), and a band job ends with its thread's
    // caches released, so a cache of one design per thread kept none of them for the next pass over the same coil (the
    // adviser's loss-temperature solve builds every band twice).
    constexpr size_t maximumSharedOperatorValues = 32 * 1024 * 1024;  // 256 MB, every entry together
    static OperatorCache<SplitOperators> operatorCache(maximumSharedOperatorValues);
    std::shared_ptr<const SplitOperators> cachedOperators;
    SplitOperators freshOperators;
    const SplitOperators* operators = nullptr;
    std::vector<double> wallPotentialPerElement;
    std::vector<double> wallFieldPerCell;
    // ABT #2384: the gap slots' reply (SlotCorrection), when the frame resolves the slots.
    std::optional<SlotCorrection> slotCorrection;
    std::vector<std::vector<double>> slotCurrentsPerElement;
    std::vector<std::vector<double>> slotCurrentsPerReaction;
    std::vector<std::vector<double>> slotPotentialPerElement;
    std::vector<std::vector<double>> slotFieldPerCell;
    // Multi-window frame (ABT #2267): per element and winding, the potential of that winding's walls (per ampere) in the
    // element's window, and per cell their field along its faces; per element, the winding whose wall scale its current
    // sets (wallGroupPerTurn), times that scale.
    std::vector<std::vector<double>> wallPotentialPerElementPerWinding;
    std::vector<std::vector<double>> wallFieldPerCellPerWinding;
    std::vector<std::optional<size_t>> wallGroupPerElement;
    std::vector<std::vector<size_t>> cellsPerTurn;
    // A round-post window (AxisymmetricWindow): every element is a ring. Each element's equation is divided by its turn's
    // circumference 2 pi r_t, so the cells of a turn still share one E_t = V_t / (2 pi r_t): R' L_e / L_t J_e + j omega
    // Lambda_e / (2 pi r_t) = E_t, Lambda_e the flux linked (read from one point of the post face, see the strand system),
    // L_e / L_t the cell's own length over the turn's (FlatTurnCells::cellLengthRatios, in every window, not only here).
    std::optional<AxisymmetricWindow> elementWindow;
    if (flatCells && impedanceModel && AxisymmetricWindow::applies(core, magnetic.get_coil())) {
        elementWindow = AxisymmetricWindow::from_core(core);
    }
    if (flatCells) {
        for (const auto& flat : flatTurnsOfBand) {
            for (size_t cellIndex = 0; cellIndex < flat.cellWidths.size(); ++cellIndex) {
                cellWidth.push_back(flat.cellWidths[cellIndex]);
                flatTurnPerCell.push_back(static_cast<size_t>(&flat - flatTurnsOfBand.data()));
                cellIndexPerGlobalCell.push_back(cellIndex);
                cellHasSheets.push_back(flat.cellScreened.at(cellIndex) ? 1 : 0);
            }
        }
        numberCells = cellWidth.size();
        cellSources = build_flat_cell_sources(flatTurnsOfBand, turns, wires, windingPerTurn, core,
                                              settings.get_magnetic_field_mirroring_neutral_cells() && AxisymmetricWindow::applies(core, magnetic.get_coil()));
        for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
            firstElementPerTurn[turnIndex] = elements.size();
            // Per unit length from the wire itself: a turn's length does not enter (the real winding can leave a turn of zero length).
            const double resistancePerLength = WindingOhmicLosses::calculate_dc_resistance_per_meter(wires[windingPerTurn[turnIndex]], temperature);
            if (split.flatTurnPerTurn[turnIndex]) {
                const auto& flat = flatTurnsOfBand[split.flatTurnPerTurn[turnIndex].value()];
                for (const auto& source : cellSources) {
                    if (source.turnIndex != turnIndex || source.kind != 0) {
                        continue;
                    }
                    SplitElement element;
                    element.turnIndex = turnIndex;
                    element.section = source.section;
                    for (const auto& image : source.images) {
                        SplitSection imaged = source.section;
                        imaged.x = image.x;
                        imaged.y = image.y;
                        imaged.region = image.region;
                        imaged.window = image.window;
                        element.images.push_back({imaged, image.weight});
                        element.isImage.push_back(image.isImage);
                    }
                    // The turn's DC resistance over the cell's share of its section, over the cell's own length.
                    // (a cell's share is its width times its height over the area all the turn's cells hold).
                    element.resistancePerLength = resistancePerLength * flat.cellArea / (flat.cellWidths[source.cellIndex] * flat.cellHeights.at(source.cellIndex)) *
                                                  flat.cellLengthRatios.at(source.cellIndex);
                    element.globalCell = source.globalCell;
                    element.kernel = source.kernel;
                    element.rectangle = true;
                    element.filamentRadiusSquared = 0;
                    elements.push_back(std::move(element));
                }
                continue;
            }
            SplitElement element;
            element.turnIndex = turnIndex;
            element.section = sectionPerTurn[turnIndex];
            element.images = sourcesPerTurn[turnIndex];
            element.resistancePerLength = resistancePerLength * conductorLengthRatioPerTurn[turnIndex];
            element.rectangle = !element.section.round;
            if (element.rectangle) {
                element.kernel = RectangleFieldKernel(element.section.halfWidth, element.section.halfHeight);
                element.filamentRadiusSquared = 0;
            }
            else {
                // The field step's filament with its uniform interior, at the wire's outer radius.
                const double outerRadius = wires[windingPerTurn[turnIndex]].get_maximum_outer_width() / 2;
                element.filamentRadiusSquared = outerRadius * outerRadius;
            }
            elements.push_back(std::move(element));
        }
        const size_t numberElements = elements.size();
        const double mu0Over2Pi = Constants().vacuumPermeability / (2 * std::numbers::pi);
        // Round-post window: per element, its turn's radius, its own wall correction, and the flux reference.
        std::vector<double> turnRadiusPerElement(numberElements, 0.0);
        std::vector<AxisymmetricWindow::Correction> correctionPerElement;
        std::vector<AxisymmetricWindow::Correction> correctionPerFacePair;
        std::optional<AxisymmetricWindow::WallSources> elementWallSources;
        const double referenceRadius = elementWindow ? elementWindow->post_radius() : 0.0;
        const double referenceHeight = elementWindow ? elementWindow->bottom() : 0.0;
        // Read once: this lambda runs per operator entry and image, and a Constants holds the painter's colour strings.
        const double mu0 = Constants().vacuumPermeability;
        auto ring_flux_of_section = [&](const SplitSection& target, const SplitSection& source, bool self) {
            if (self) {
                return mu0 * target.x * (std::log(8 * target.x) - 2 - split_mean_log(target, target));
            }
            double flux = AxisymmetricWindow::ring_flux(source.x, source.y, target.x, target.y);
            // Far apart, ln d - <ln> is the far series alone: no square root or logarithm of d to cancel.
            if (target.angle == 0 && source.angle == 0) {
                if (const auto excess = split_log_excess_far(target, source)) {
                    return flux + mu0 * std::sqrt(target.x * source.x) * excess.value();
                }
            }
            const double centreDistance = std::hypot(target.x - source.x, target.y - source.y);
            if (centreDistance > 0) {
                flux += mu0 * std::sqrt(target.x * source.x) * (std::log(centreDistance) - split_mean_log(target, source));
            }
            return flux;
        };
        auto add_section_to_mismatch = [&](AxisymmetricWindow::WallMismatch& mismatch, double current, const SplitSection& section) {
            if (section.round) {
                elementWindow->add_ring(mismatch, current, section.x, section.y);
            }
            else {
                add_rectangle_to_wall_mismatch(elementWindow.value(), mismatch, current, section.x, section.y, section.halfWidth, section.halfHeight);
            }
        };
        if (elementWindow) {
            correctionPerElement.resize(numberElements);
            for (size_t elementIndex = 0; elementIndex < numberElements; ++elementIndex) {
                auto& element = elements[elementIndex];
                turnRadiusPerElement[elementIndex] = sectionPerTurn[element.turnIndex].x;
                auto mismatch = elementWindow->empty_mismatch();
                for (size_t imageIndex = 0; imageIndex < element.images.size(); ++imageIndex) {
                    const bool conductor = element.isImage.empty() ? imageIndex == static_cast<size_t>(AxisymmetricWindow::planeImages) : !element.isImage[imageIndex];
                    if (conductor) {
                        add_section_to_mismatch(mismatch, element.images[imageIndex].second, element.images[imageIndex].first);
                    }
                }
                correctionPerElement[elementIndex] = elementWindow->solve(mismatch);
            }
            elementWallSources = elementWindow->wall_sources(CoilMesher::generate_window_wall_sheet_sources(magnetic, operatingPoint));
        }
        // The wall sources per ampere-turn: their mean potential over each element and their field at each cell.
        wallPotentialPerElement.assign(numberElements, 0.0);
        if (elementWindow) {
            const double wallReference = elementWindow->wall_flux(elementWallSources.value(), referenceRadius, referenceHeight);
            for (size_t elementIndex = 0; elementIndex < numberElements; ++elementIndex) {
                const auto& section = elements[elementIndex].section;
                wallPotentialPerElement[elementIndex] = (elementWindow->wall_flux(elementWallSources.value(), section.x, section.y) - wallReference) /
                                                        (2 * std::numbers::pi * turnRadiusPerElement[elementIndex]);
            }
        }
        if (multiWindowFrame) {
            wallPotentialPerElementPerWinding.assign(numberElements, std::vector<double>(numberWindings, 0.0));
            wallGroupPerElement.assign(numberElements, std::nullopt);
            for (size_t elementIndex = 0; elementIndex < numberElements; ++elementIndex) {
                wallGroupPerElement[elementIndex] = wallGroupPerTurn[elements[elementIndex].turnIndex];
            }
            for (const auto& sheet : sheets) {
                const auto source = sheet_section(sheet);
                for (size_t elementIndex = 0; elementIndex < numberElements; ++elementIndex) {
                    if (windowPerTurn[elements[elementIndex].turnIndex] == sheet.window) {
                        wallPotentialPerElementPerWinding[elementIndex][sheet.winding.value()] -=
                            mu0Over2Pi * sheet.current * split_mean_log(elements[elementIndex].section, source);
                    }
                }
            }
        }
        else {
            // The walls' sum over an element depends on its section and the sheets alone: elements a caller already summed
            // (the round turns in every band, every element at another operating point) are taken from there (ABT #4191).
            WallPotentialsOfSheets wallPotentials;
            std::vector<size_t> freshElements;
            if (!sheets.empty()) {
                wallPotentials = wall_potentials_of(sheets);
                for (size_t elementIndex = 0; elementIndex < numberElements; ++elementIndex) {
                    if (elementWindow || !wallPotentials.find(elements[elementIndex].section, wallPotentialPerElement[elementIndex])) {
                        freshElements.push_back(elementIndex);
                    }
                }
            }
            for (const auto& sheet : sheets) {
                SplitSection source;
                source.x = 0.5 * (sheet.start[0] + sheet.end[0]);
                source.y = 0.5 * (sheet.start[1] + sheet.end[1]);
                source.halfWidth = 0.5 * std::abs(sheet.end[0] - sheet.start[0]);
                source.halfHeight = 0.5 * std::abs(sheet.end[1] - sheet.start[1]);
                for (size_t elementIndex : freshElements) {
                    wallPotentialPerElement[elementIndex] -= mu0Over2Pi * sheet.current * split_mean_log(elements[elementIndex].section, source);
                }
            }
            if (!elementWindow) {
                for (size_t elementIndex : freshElements) {
                    wallPotentials.keep(elements[elementIndex].section, wallPotentialPerElement[elementIndex]);
                }
            }
        }
        // A ring has no window walls: the ferrite's reply is the sources' Kelvin images.
        MagneticFieldStrengthMmfBoundaryModel wallModel;
        if (!ringModel) {
            wallModel.setup_window_boundary(magnetic, operatingPoint);
        }

        // Per cell: its position, the axis its faces run along, its turn, its element and its two face sheets.
        std::vector<double> cellX(numberCells);
        std::vector<double> cellY(numberCells);
        std::vector<bool> cellAlongX(numberCells);
        std::vector<double> cellAngle(numberCells, 0.0);
        std::vector<size_t> cellTurn(numberCells);
        std::vector<std::vector<size_t>> faceSourcesPerCell(numberCells);  // none for an end piece
        for (size_t sourceIndex = 0; sourceIndex < cellSources.size(); ++sourceIndex) {
            const auto& source = cellSources[sourceIndex];
            if (source.kind == 0) {
                cellX[source.globalCell] = source.section.x;
                cellY[source.globalCell] = source.section.y;
                cellAlongX[source.globalCell] = flatTurnsOfBand[source.flatIndex].wideAlongX;
                cellAngle[source.globalCell] = flatTurnsOfBand[source.flatIndex].angle;
                cellTurn[source.globalCell] = source.turnIndex;
            }
            else {
                faceSourcesPerCell[source.globalCell].push_back(sourceIndex);
            }
        }
        cellsPerTurn.assign(turns.size(), {});
        for (size_t cell = 0; cell < numberCells; ++cell) {
            cellsPerTurn[cellTurn[cell]].push_back(cell);
        }
        // The field's component along a cell's faces: along its wide axis, in its conductor's frame.
        std::vector<std::pair<double, double>> cellWideDirection(numberCells);
        for (size_t cell = 0; cell < numberCells; ++cell) {
            cellWideDirection[cell] = cellAlongX[cell] ? std::pair<double, double>{std::cos(cellAngle[cell]), std::sin(cellAngle[cell])}
                                                       : std::pair<double, double>{-std::sin(cellAngle[cell]), std::cos(cellAngle[cell])};
        }
        auto along_faces = [&](size_t cell, std::pair<double, double> field) {
            if (cellAngle[cell] == 0) {
                return cellAlongX[cell] ? field.first : field.second;
            }
            return field.first * cellWideDirection[cell].first + field.second * cellWideDirection[cell].second;
        };
        wallFieldPerCell.assign(numberCells, 0.0);
        if (multiWindowFrame) {
            wallFieldPerCellPerWinding.assign(numberCells, std::vector<double>(numberWindings, 0.0));
            for (size_t cell = 0; cell < numberCells; ++cell) {
                if (!cellHasSheets[cell]) {
                    continue;  // an end piece's field feeds nothing
                }
                const auto fieldPerWinding = wallModel.get_window_boundary_field_per_winding(cellX[cell], cellY[cell]);
                for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                    wallFieldPerCellPerWinding[cell][windingIndex] = along_faces(cell, fieldPerWinding[windingIndex]);
                }
            }
        }
        else if (!ringModel) {
            for (size_t cell = 0; cell < numberCells; ++cell) {
                if (!cellHasSheets[cell]) {
                    continue;  // an end piece's field feeds nothing
                }
                wallFieldPerCell[cell] = along_faces(cell, wallModel.get_window_boundary_field(cellX[cell], cellY[cell], 1.0));
            }
        }
        // ABT #2384: the gap slots' reply (SlotCorrection): per element and per cell's face pair, the pieces' currents per unit
        // of theirs; per element, the pieces' mean potential over it; per cell, their field along its faces.
        if (!ringModel && !multiWindowFrame && !elementWindow) {
            slotCorrection = SlotCorrection::of(magnetic);
        }
        if (slotCorrection) {
            const size_t numberPieces = slotCorrection->number_pieces();
            slotCurrentsPerElement.resize(numberElements);
            slotPotentialPerElement.assign(numberElements, std::vector<double>(numberPieces, 0.0));
            for (size_t elementIndex = 0; elementIndex < numberElements; ++elementIndex) {
                const auto& section = elements[elementIndex].section;
                slotCurrentsPerElement[elementIndex] = slotCorrection->currents_over_section(section.x, section.y, section.halfWidth, section.halfHeight, section.angle,
                                                                                            section.round, section.radius);
                // Images near the element: each piece's exact mean log. Far ones (2 mouth widths and 8 element sizes off):
                // ln |zeta_k - z| = Re ln(D + delta_k), D = image centre - element centre, expanded in the piece's moments
                // <delta^n> = (sigma j)^n <y^n>, plus the element's own second moment, -<(z - c)^2> / (2 D^2).
                const std::complex<double> centre(section.x, section.y);
                // moment2() is negative for a section taller than wide: turned as a factor, never as std::polar's magnitude
                // (a negative magnitude is undefined; libc++, the WASM engine's library, returns NaN for it).
                const std::complex<double> secondMoment = section.moment2() * std::polar(1.0, 2 * section.angle);
                for (const auto& multipole : slotCorrection->multipoles) {
                    for (size_t image = 0; image < multipole.imageCentres.size(); ++image) {
                        const std::complex<double> distance = multipole.imageCentres[image] - centre;
                        const double factor = multipole.imageFactors[image];
                        if (std::norm(distance) >= multipole.farDistanceSquared && std::abs(distance) >= 8 * section.reach()) {
                            const std::complex<double> inverse = 1.0 / distance;
                            const std::complex<double> sigmaJ(0, multipole.imageMirrored[image] ? -1.0 : 1.0);
                            const double common = std::log(std::abs(distance)) - (secondMoment * inverse * inverse).real() / 2;
                            for (size_t piece = 0; piece < multipole.numberPieces; ++piece) {
                                std::complex<double> series = 0;
                                std::complex<double> power = 1;
                                for (size_t n = 1; n < SlotCorrection::MouthMultipole::terms; ++n) {
                                    power *= sigmaJ * inverse;
                                    series += ((n % 2 == 1) ? 1.0 : -1.0) * multipole.pieceMoments[piece][n] * power / static_cast<double>(n);
                                }
                                slotPotentialPerElement[elementIndex][multipole.firstPiece + piece] -= mu0Over2Pi * factor * (common + series.real());
                            }
                            continue;
                        }
                        for (size_t piece = 0; piece < multipole.numberPieces; ++piece) {
                            const auto& sheet = slotCorrection->imagedSheetsPerPiece[multipole.firstPiece + piece][image];
                            slotPotentialPerElement[elementIndex][multipole.firstPiece + piece] -= mu0Over2Pi * sheet.current * split_mean_log(section, sheet_section(sheet));
                        }
                    }
                }
            }
            slotCurrentsPerReaction.assign(numberCells, std::vector<double>(numberPieces, 0.0));
            for (const auto& source : cellSources) {
                if (source.kind == 0) {
                    continue;
                }
                const auto& section = source.section;
                const auto currents = slotCorrection->currents_over_section(section.x, section.y, section.halfWidth, section.halfHeight, section.angle, section.round,
                                                                            section.radius);
                for (size_t piece = 0; piece < numberPieces; ++piece) {
                    slotCurrentsPerReaction[source.globalCell][piece] += source.sign * currents[piece];
                }
            }
            slotFieldPerCell.assign(numberCells, std::vector<double>(numberPieces, 0.0));
            for (size_t cell = 0; cell < numberCells; ++cell) {
                if (!cellHasSheets[cell]) {
                    continue;  // an end piece's field feeds nothing
                }
                const auto pieceFields = slotCorrection->piece_fields(slotCorrection->point_basis(cellX[cell], cellY[cell]));
                for (size_t piece = 0; piece < numberPieces; ++piece) {
                    slotFieldPerCell[cell][piece] = along_faces(cell, pieceFields[piece]);
                }
            }
        }
        // The kernels, per pair. The walls are not in them: they are the same for every source (a potential and a field per
        // ampere-turn of the window), added with the product.
        // Round-post window: the face-sheet pairs' wall corrections and the cells' correction bases (the walls' reply,
        // per source; the sources' own images are the plates').
        std::vector<std::optional<AxisymmetricWindow::PointBasis>> basisPerCell;
        if (elementWindow) {
            correctionPerFacePair.resize(numberCells);
            for (size_t cell = 0; cell < numberCells; ++cell) {
                auto mismatch = elementWindow->empty_mismatch();
                for (size_t face : faceSourcesPerCell[cell]) {
                    const auto& source = cellSources[face];
                    for (const auto& image : source.images) {
                        if (!image.isImage) {
                            SplitSection imaged = source.section;
                            imaged.x = image.x;
                            imaged.y = image.y;
                            add_section_to_mismatch(mismatch, image.weight * source.sign, imaged);
                        }
                    }
                }
                correctionPerFacePair[cell] = elementWindow->solve(mismatch);
            }
            basisPerCell.resize(numberCells);
            for (size_t cell = 0; cell < numberCells; ++cell) {
                if (elementWindow->contains(std::abs(cellX[cell]), cellY[cell])) {
                    basisPerCell[cell] = elementWindow->basis_at(std::abs(cellX[cell]), cellY[cell]);
                }
            }
        }
        auto correction_along_faces = [&](size_t cell, const AxisymmetricWindow::Correction& correction) {
            if (!basisPerCell[cell]) {
                return 0.0;
            }
            auto [correctionR, correctionZ] = AxisymmetricWindow::correction_field(correction, basisPerCell[cell].value());
            return along_faces(cell, {cellX[cell] < 0 ? -correctionR : correctionR, correctionZ});
        };
        // Flux linked per unit length of the target's turn: Lambda / (2 pi r_t). The image's flux through the reference circle
        // depends on the image alone: read once per image (referenceFlux), on its first use.
        auto ring_potential = [&](size_t target, const SplitSection& image, double weight, bool self, std::optional<double>& referenceFlux) {
            const auto& section = elements[target].section;
            const double linked = ring_flux_of_section(section, image, self);
            if (!referenceFlux) {
                referenceFlux = AxisymmetricWindow::ring_flux(image.x, image.y, referenceRadius, referenceHeight);
            }
            return weight * (linked - referenceFlux.value());
        };
        std::vector<std::vector<std::optional<double>>> referenceFluxPerElementImage(elementWindow ? numberElements : 0);
        for (size_t elementIndex = 0; elementIndex < referenceFluxPerElementImage.size(); ++elementIndex) {
            referenceFluxPerElementImage[elementIndex].assign(elements[elementIndex].images.size(), std::nullopt);
        }
        std::vector<std::vector<std::optional<double>>> referenceFluxPerSourceImage(elementWindow ? cellSources.size() : 0);
        for (size_t sourceIndex = 0; sourceIndex < referenceFluxPerSourceImage.size(); ++sourceIndex) {
            referenceFluxPerSourceImage[sourceIndex].assign(cellSources[sourceIndex].images.size(), std::nullopt);
        }
        // Per target element, its correction flux basis (read against the reference circle), built once.
        std::vector<std::optional<AxisymmetricWindow::FluxBasis>> fluxBasisPerElement(elementWindow ? elements.size() : 0);
        auto correction_potential = [&](size_t target, const AxisymmetricWindow::Correction& correction) {
            if (!fluxBasisPerElement[target]) {
                const auto& section = elements[target].section;
                fluxBasisPerElement[target] = elementWindow->flux_basis_between(section.x, section.y, referenceRadius, referenceHeight);
            }
            return AxisymmetricWindow::correction_flux(correction, fluxBasisPerElement[target].value());
        };
        // Reads every image's reference flux and every element's flux basis before the operators are built, so that their
        // entries depend on their pair alone and the operators of a round-post window are built on several threads. A
        // reading that throws is left unread: the entry that first needs it reads it again, in the build's order, and
        // throws there as before; the operators are then built in order (returns false).
        auto read_round_post_references = [&]() {
            bool everyOneRead = true;
            auto read = [&](auto& slot, const auto& reading) {
                try {
                    slot = reading();
                }
                catch (...) {
                    everyOneRead = false;  // thrown again where it is first used
                }
            };
            for (size_t elementIndex = 0; elementIndex < referenceFluxPerElementImage.size(); ++elementIndex) {
                for (size_t imageIndex = 0; imageIndex < elements[elementIndex].images.size(); ++imageIndex) {
                    const auto& image = elements[elementIndex].images[imageIndex].first;
                    read(referenceFluxPerElementImage[elementIndex][imageIndex], [&]() { return AxisymmetricWindow::ring_flux(image.x, image.y, referenceRadius, referenceHeight); });
                }
            }
            for (size_t sourceIndex = 0; sourceIndex < referenceFluxPerSourceImage.size(); ++sourceIndex) {
                for (size_t imageIndex = 0; imageIndex < cellSources[sourceIndex].images.size(); ++imageIndex) {
                    const auto& image = cellSources[sourceIndex].images[imageIndex];
                    read(referenceFluxPerSourceImage[sourceIndex][imageIndex], [&]() { return AxisymmetricWindow::ring_flux(image.x, image.y, referenceRadius, referenceHeight); });
                }
            }
            for (size_t target = 0; target < fluxBasisPerElement.size(); ++target) {
                const auto& section = elements[target].section;
                read(fluxBasisPerElement[target], [&]() { return elementWindow->flux_basis_between(section.x, section.y, referenceRadius, referenceHeight); });
            }
            return everyOneRead;
        };
        // A rectangular window's far lattice images, summed once (FarLattice): the elements' and the face sheets'.
        FarLattice elementFarLattice;
        FarLattice sheetFarLattice;
        std::vector<char> farImagesPerElement;  // per element: its far images come from elementFarLattice
        if (!elementWindow && !toroidRegions.toroid) {
            bool plain = true;
            double maximumReach = 0;
            for (const auto& element : elements) {
                plain = plain && element.section.angle == 0;
                maximumReach = std::max(maximumReach, element.section.reach());
                for (const auto& [image, weight] : element.images) {
                    plain = plain && !image.window && image.angle == 0;
                }
            }
            for (const auto& source : cellSources) {
                plain = plain && source.section.angle == 0;
                maximumReach = std::max(maximumReach, source.section.reach());
                for (const auto& image : source.images) {
                    plain = plain && !image.window;
                }
            }
            if (plain) {
                std::vector<std::array<double, 2>> positions;
                std::vector<std::vector<std::array<double, 3>>> imagesPerSource;
                std::vector<size_t> conductorIndex;
                for (const auto& element : elements) {
                    positions.push_back({element.section.x, element.section.y});
                    imagesPerSource.emplace_back();
                    size_t conductor = element.images.size();
                    for (size_t k = 0; k < element.images.size(); ++k) {
                        imagesPerSource.back().push_back({element.images[k].first.x, element.images[k].first.y, element.images[k].second});
                        const bool isImage = element.isImage.empty() ? imageFlagsPerTurn[element.turnIndex].at(k) : element.isImage[k];
                        if (!isImage) {
                            conductor = k;
                        }
                    }
                    conductorIndex.push_back(conductor);
                }
                const bool conductors = std::none_of(conductorIndex.begin(), conductorIndex.end(), [&](size_t k) { return k >= imagesPerSource[0].size(); });
                // Read at the elements (potentials) and at the cells' centres (fields).
                std::vector<std::array<double, 2>> targets = positions;
                for (size_t cell = 0; cell < numberCells; ++cell) {
                    targets.push_back({cellX[cell], cellY[cell]});
                }
                if (conductors) {
                    elementFarLattice = FarLattice::build(positions, imagesPerSource, conductorIndex, maximumReach, splitOperatorTolerance, targets);
                }
                positions.clear();
                imagesPerSource.clear();
                conductorIndex.clear();
                for (const auto& source : cellSources) {
                    if (source.kind == 0) {
                        continue;
                    }
                    positions.push_back({source.section.x, source.section.y});
                    imagesPerSource.emplace_back();
                    size_t conductor = source.images.size();
                    for (size_t k = 0; k < source.images.size(); ++k) {
                        imagesPerSource.back().push_back({source.images[k].x, source.images[k].y, source.images[k].weight});
                        if (!source.images[k].isImage) {
                            conductor = k;
                        }
                    }
                    conductorIndex.push_back(conductor);
                }
                if (!positions.empty() && std::none_of(conductorIndex.begin(), conductorIndex.end(), [&](size_t k) { return k >= imagesPerSource[0].size(); })) {
                    sheetFarLattice = FarLattice::build(positions, imagesPerSource, conductorIndex, maximumReach, splitOperatorTolerance, targets);
                }
            }
        }
        // The conductor's own weight per element and per face sheet (the lattice's factors are relative to it).
        auto conductor_weight_of_element = [&](size_t element) {
            for (size_t k = 0; k < elements[element].images.size(); ++k) {
                if (elementFarLattice.classPerImage[k] < 0 &&
                    !(elements[element].isImage.empty() ? imageFlagsPerTurn[elements[element].turnIndex].at(k) : elements[element].isImage[k])) {
                    return elements[element].images[k].second;
                }
            }
            throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Parallel current split: an element has no conductor among its images");
        };
        std::vector<double> conductorWeightPerElement(elementFarLattice.valid ? numberElements : 0);
        for (size_t element = 0; element < conductorWeightPerElement.size(); ++element) {
            conductorWeightPerElement[element] = conductor_weight_of_element(element);
        }
        // The conductor's own term between two axis-aligned rectangles depends only on their sizes and relative position:
        // a winding's flat turns repeat it from turn to turn (every end piece of every bar), so it is kept per relative
        // geometry, rounded to a picometre (ABT #2528).
        ConductorMeanLogMemo conductorMeanLog;
        auto conductor_mean_log = [&](const SplitSection& target, const SplitSection& image) {
            if (target.angle != 0 || image.angle != 0 || target.round || image.round) {
                return split_mean_log(target, image);
            }
            auto q = [](double x) { return static_cast<int64_t>(std::llround(x * 1e12)); };
            const int64_t key[ConductorMeanLogMemo::keyLength]{q(image.x - target.x), q(image.y - target.y), q(target.halfWidth), q(target.halfHeight),
                                                               q(image.halfWidth), q(image.halfHeight)};
            if (const double* found = conductorMeanLog.find(key)) {
                return *found;
            }
            const double value = split_mean_log(target, image);
            conductorMeanLog.emplace(key, value);
            return value;
        };
        auto potential_entry = [&](size_t target, size_t source) {
            if (elementWindow) {
                double linkage = 0;
                const auto& images = elements[source].images;
                for (size_t imageIndex = 0; imageIndex < images.size(); ++imageIndex) {
                    const auto& [image, weight] = images[imageIndex];
                    const bool conductor = elements[source].isImage.empty() ? imageIndex == static_cast<size_t>(AxisymmetricWindow::planeImages)
                                                                            : !elements[source].isImage[imageIndex];
                    linkage += ring_potential(target, image, weight, target == source && conductor, referenceFluxPerElementImage[source][imageIndex]);
                }
                linkage += correction_potential(target, correctionPerElement[source]);
                return linkage / (2 * std::numbers::pi * turnRadiusPerElement[target]);
            }
            double potential = 0;
            const auto& targetSection = elements[target].section;
            const auto& images = elements[source].images;
            const size_t summedImages = elementFarLattice.summed_images(images.size());
            for (size_t index = 0; index < summedImages; ++index) {
                const size_t k = elementFarLattice.summed_image(index);
                const auto& [image, weight] = images[k];
                if (toroidRegions.reaches(image, targetSection.x, targetSection.y)) {
                    const bool conductor = elements[source].isImage.empty() ? !imageFlagsPerTurn[elements[source].turnIndex].at(k) : !elements[source].isImage[k];
                    potential -= weight * (conductor ? conductor_mean_log(targetSection, image) : split_mean_log(targetSection, image));
                }
            }
            if (elementFarLattice.valid) {
                potential -= conductorWeightPerElement[source] * elementFarLattice.mean_log(targetSection, elements[source].section);
            }
            return mu0Over2Pi * potential;
        };
        auto reaction_potential_entry = [&](size_t target, size_t cell) {
            if (elementWindow) {
                double linkage = 0;
                for (size_t face : faceSourcesPerCell[cell]) {
                    const auto& source = cellSources[face];
                    for (size_t imageIndex = 0; imageIndex < source.images.size(); ++imageIndex) {
                        const auto& image = source.images[imageIndex];
                        SplitSection imaged = source.section;
                        imaged.x = image.x;
                        imaged.y = image.y;
                        linkage += source.sign * ring_potential(target, imaged, image.weight, false, referenceFluxPerSourceImage[face][imageIndex]);
                    }
                }
                linkage += correction_potential(target, correctionPerFacePair[cell]);
                return linkage / (2 * std::numbers::pi * turnRadiusPerElement[target]);
            }
            double total = 0;
            for (size_t face : faceSourcesPerCell[cell]) {
                const auto& source = cellSources[face];
                double potential = 0;
                const auto& targetSection = elements[target].section;
                double conductorWeight = 0;
                for (size_t k = 0; k < source.images.size(); ++k) {
                    const auto& image = source.images[k];
                    if (!image.isImage) {
                        conductorWeight = image.weight;
                    }
                    if (sheetFarLattice.valid && sheetFarLattice.classPerImage[k] >= 0) {
                        continue;
                    }
                    if (!toroidRegions.reaches(image, targetSection.x, targetSection.y)) {
                        continue;
                    }
                    SplitSection imaged = source.section;
                    imaged.x = image.x;
                    imaged.y = image.y;
                    potential -= image.weight * split_mean_log(targetSection, imaged);
                }
                if (sheetFarLattice.valid) {
                    potential -= conductorWeight * sheetFarLattice.mean_log(targetSection, source.section);
                }
                total += mu0Over2Pi * source.sign * potential;
            }
            return total;
        };
        auto field_per_element_entry = [&](size_t cell, size_t source) {
            const auto& element = elements[source];
            double field = 0;
            if (elementFarLattice.valid) {
                const double filament[3] = {1.0, 0.0, 0.0};
                const auto [farX, farY] = elementFarLattice.field(cellX[cell], cellY[cell], element.section.x, element.section.y,
                                                                  element.rectangle ? element.kernel.moments : filament);
                field += along_faces(cell, {conductorWeightPerElement[source] * farX, conductorWeightPerElement[source] * farY});
            }
            const size_t summedImages = elementFarLattice.summed_images(element.images.size());
            for (size_t index = 0; index < summedImages; ++index) {
                const size_t imageIndex = elementFarLattice.summed_image(index);
                const auto& [image, weight] = element.images[imageIndex];
                // A rectangle's own field vanishes at its centre: the cell itself adds nothing there.
                if (element.globalCell && element.globalCell.value() == cell && !element.isImage[imageIndex]) {
                    continue;
                }
                if (!toroidRegions.reaches(image, cellX[cell], cellY[cell])) {
                    continue;
                }
                if (element.rectangle) {
                    field += along_faces(cell, turned_rectangle_field(element.kernel, image.angle, cellX[cell] - image.x, cellY[cell] - image.y, weight));
                    if (elementWindow) {
                        field += along_faces(cell, axisymmetric_rectangle_curvature_field(weight, image.x, image.y, element.kernel.a, element.kernel.b,
                                                                                          image.angle, cellX[cell], cellY[cell]));
                    }
                }
                else {
                    const double distanceX = image.x - cellX[cell];
                    const double distanceY = image.y - cellY[cell];
                    const double squaredDistance = distanceX * distanceX + distanceY * distanceY;
                    if (elementWindow && squaredDistance > element.filamentRadiusSquared) {
                        field += along_faces(cell, axisymmetric_ring_field(weight, image.x, image.y, cellX[cell], cellY[cell]));
                    }
                    else {
                        const double divisor = 2 * std::numbers::pi * std::max(squaredDistance, element.filamentRadiusSquared);
                        field += along_faces(cell, {-weight * distanceY / divisor, weight * distanceX / divisor});
                    }
                }
            }
            if (elementWindow) {
                field += correction_along_faces(cell, correctionPerElement[source]);
            }
            return field;
        };
        // The face sheets of a cell at another: with `own`, only the conductor's own sheets (not their images). The split
        // takes every sheet, its own turn's included (the slab relation holds the field inside the conductor, see
        // reaction_per_field_at); the own sheets are kept apart only to report the field from outside the slab.
        auto face_field = [&](size_t cell, size_t other) {
            double total = 0;
            for (size_t face : faceSourcesPerCell[other]) {
                const auto& source = cellSources[face];
                double field = 0;
                const bool farTable = sheetFarLattice.valid;
                const size_t summedImages = sheetFarLattice.summed_images(source.images.size());  // the conductor among them
                for (size_t index = 0; index < summedImages; ++index) {
                    const auto& image = source.images[sheetFarLattice.summed_image(index)];
                    if (farTable && !image.isImage) {
                        const auto [farX, farY] = sheetFarLattice.field(cellX[cell], cellY[cell], source.section.x, source.section.y, source.kernel.moments);
                        field += along_faces(cell, {image.weight * farX, image.weight * farY});
                    }
                    if (!toroidRegions.reaches(image, cellX[cell], cellY[cell])) {
                        continue;
                    }
                    field += along_faces(cell, turned_rectangle_field(source.kernel, source.section.angle, cellX[cell] - image.x, cellY[cell] - image.y, image.weight));
                    if (elementWindow) {
                        field += along_faces(cell, axisymmetric_rectangle_curvature_field(image.weight, image.x, image.y, source.kernel.a, source.kernel.b,
                                                                                          source.section.angle, cellX[cell], cellY[cell]));
                    }
                }
                total += source.sign * field;
            }
            // The walls' reply to a cell's face sheets reaches every cell.
            if (elementWindow) {
                total += correction_along_faces(cell, correctionPerFacePair[other]);
            }
            return total;
        };
        // The cache key: every input the operators are computed from.
        std::vector<double> geometryKey;
        {
            geometryKey.reserve((16 + 4 * cellSources.front().images.size()) * (numberElements + cellSources.size()));
            auto push_section = [&](const SplitSection& section) {
                geometryKey.insert(geometryKey.end(), {section.x, section.y, section.halfWidth, section.halfHeight, section.radius, section.round ? 1.0 : 0.0,
                                                       section.angle, static_cast<double>(section.region), section.window ? static_cast<double>(section.window.value()) : -1.0});
            };
            geometryKey.insert(geometryKey.end(), {static_cast<double>(numberElements), static_cast<double>(numberCells), static_cast<double>(cellSources.size()),
                                                   splitOperatorTolerance});
            for (const auto& element : elements) {
                push_section(element.section);
                geometryKey.insert(geometryKey.end(), {static_cast<double>(element.turnIndex), static_cast<double>(element.images.size()),
                                                       element.globalCell ? static_cast<double>(element.globalCell.value()) : -1.0,
                                                       element.rectangle ? 1.0 : 0.0, element.filamentRadiusSquared, element.kernel.a, element.kernel.b});
                // An image is its element's section elsewhere: its place, weight and flags, and whatever of the section is not
                // the element's own, bit for bit (ABT #4191: the images were half of what an entry of the cache holds).
                const auto& own = element.section;
                for (size_t imageIndex = 0; imageIndex < element.images.size(); ++imageIndex) {
                    const auto& [image, weight] = element.images[imageIndex];
                    const double imageShape[4]{image.halfWidth, image.halfHeight, image.radius, image.angle};
                    const double ownShape[4]{own.halfWidth, own.halfHeight, own.radius, own.angle};
                    const bool sameShape = image.round == own.round && std::memcmp(imageShape, ownShape, sizeof(ownShape)) == 0;
                    // Small whole numbers, packed exactly: the shape's flag, the image's flag (none, conductor, image), its
                    // roundness, its region and its window.
                    const double where = (sameShape ? 1.0 : 0.0) + 2.0 * (element.isImage.empty() ? 0.0 : (element.isImage[imageIndex] ? 2.0 : 1.0)) + 8.0 * (image.round ? 1.0 : 0.0) +
                                         16.0 * static_cast<double>(image.region) + 128.0 * (image.window ? 1.0 + static_cast<double>(image.window.value()) : 0.0);
                    geometryKey.insert(geometryKey.end(), {where, image.x, image.y, weight});
                    if (!sameShape) {
                        geometryKey.insert(geometryKey.end(), imageShape, imageShape + 4);
                    }
                }
            }
            for (const auto& source : cellSources) {
                push_section(source.section);
                geometryKey.insert(geometryKey.end(), {static_cast<double>(source.kind), static_cast<double>(source.globalCell), static_cast<double>(source.turnIndex),
                                                       source.sign, source.kernel.a, source.kernel.b, static_cast<double>(source.images.size())});
                if (source.kind == 0) {
                    continue;  // a cell's images are its element's, above
                }
                for (const auto& image : source.images) {
                    const double where = (image.isImage ? 1.0 : 0.0) + 2.0 * static_cast<double>(image.region) + 16.0 * (image.window ? 1.0 + static_cast<double>(image.window.value()) : 0.0);
                    geometryKey.insert(geometryKey.end(), {image.x, image.y, image.weight, where});
                }
            }
            for (size_t cell = 0; cell < numberCells; ++cell) {
                geometryKey.insert(geometryKey.end(), cellAlongX[cell] ? 1.0 : 0.0);
            }
        }
        // ... and what the operators read besides the sections (ABT #2691): the toroid's regions (which sources reach a point,
        // the far lattice's gate), the round-post window (its ring kernels and wall corrections), the image flags, the cells'
        // points, and the turns' positions with their elements and cells (the preconditioner's groups). A key without one of
        // them could hand a design another's operators, now that the cache is shared by every design of the process.
        {
            geometryKey.insert(geometryKey.end(), {toroidRegions.toroid ? 1.0 : 0.0, toroidRegions.innerRadiusSquared, toroidRegions.outerRadiusSquared,
                                                   static_cast<double>(toroidRegions.windows.size())});
            for (const auto& window : toroidRegions.windows) {
                geometryKey.insert(geometryKey.end(), {window.x0, window.y0, window.x1, window.y1});
            }
            if (elementWindow) {
                geometryKey.insert(geometryKey.end(), {1.0, elementWindow->post_radius(), elementWindow->outer_radius(), elementWindow->bottom(), elementWindow->top()});
            }
            else {
                geometryKey.push_back(0.0);
            }
            geometryKey.push_back(static_cast<double>(turns.size()));
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                geometryKey.insert(geometryKey.end(), {turns[turnIndex].get_coordinates()[0], turns[turnIndex].get_coordinates()[1],
                                                       static_cast<double>(firstElementPerTurn[turnIndex]), static_cast<double>(cellsPerTurn[turnIndex].size()),
                                                       static_cast<double>(imageFlagsPerTurn[turnIndex].size())});
                for (size_t cell : cellsPerTurn[turnIndex]) {
                    geometryKey.push_back(static_cast<double>(cell));
                }
                for (char flag : imageFlagsPerTurn[turnIndex]) {
                    geometryKey.push_back(flag ? 1.0 : 0.0);
                }
            }
            geometryKey.insert(geometryKey.end(), cellX.begin(), cellX.end());
            geometryKey.insert(geometryKey.end(), cellY.begin(), cellY.end());
        }
        // Bitwise comparison: a key that matches was built from the same bits.
        cachedOperators = operatorCache.find(geometryKey);
        ++(cachedOperators ? splitOperatorsCacheHits : splitOperatorsCacheMisses);
        if (cachedOperators) {
            operators = cachedOperators.get();
        }
        else {
            std::vector<std::array<double, 2>> elementPoints(numberElements);
            for (size_t element = 0; element < numberElements; ++element) {
                elementPoints[element] = {elements[element].section.x, elements[element].section.y};
            }
            std::vector<std::array<double, 2>> cellPoints(numberCells);
            for (size_t cell = 0; cell < numberCells; ++cell) {
                cellPoints[cell] = {cellX[cell], cellY[cell]};
            }
            {
                std::vector<size_t> order(turns.size());
                std::iota(order.begin(), order.end(), 0);
                std::vector<std::vector<size_t>> turnsPerGroup;
                std::function<void(size_t, size_t)> halve = [&](size_t begin, size_t end) {
                    if (end - begin <= splitPreconditionerGroupTurns) {
                        turnsPerGroup.emplace_back(order.begin() + static_cast<std::ptrdiff_t>(begin), order.begin() + static_cast<std::ptrdiff_t>(end));
                        return;
                    }
                    double extent[2];
                    for (size_t axis = 0; axis < 2; ++axis) {
                        double minimum = std::numeric_limits<double>::max();
                        double maximum = std::numeric_limits<double>::lowest();
                        for (size_t index = begin; index < end; ++index) {
                            minimum = std::min(minimum, turns[order[index]].get_coordinates()[axis]);
                            maximum = std::max(maximum, turns[order[index]].get_coordinates()[axis]);
                        }
                        extent[axis] = maximum - minimum;
                    }
                    const size_t axis = extent[0] >= extent[1] ? 0 : 1;
                    const size_t middle = begin + (end - begin) / 2;
                    std::nth_element(order.begin() + static_cast<std::ptrdiff_t>(begin), order.begin() + static_cast<std::ptrdiff_t>(middle),
                                     order.begin() + static_cast<std::ptrdiff_t>(end), [&](size_t first, size_t second) {
                                         const double a = turns[first].get_coordinates()[axis];
                                         const double b = turns[second].get_coordinates()[axis];
                                         return a < b || (a == b && first < second);
                                     });
                    halve(begin, middle);
                    halve(middle, end);
                };
                if (!turns.empty()) {
                    halve(0, turns.size());
                }
                freshOperators.elementsPerGroup.assign(turnsPerGroup.size(), {});
                freshOperators.cellsPerGroup.assign(turnsPerGroup.size(), {});
                for (size_t group = 0; group < turnsPerGroup.size(); ++group) {
                    std::sort(turnsPerGroup[group].begin(), turnsPerGroup[group].end());
                    for (size_t turnIndex : turnsPerGroup[group]) {
                        const size_t first = firstElementPerTurn[turnIndex];
                        const size_t last = turnIndex + 1 < turns.size() ? firstElementPerTurn[turnIndex + 1] : numberElements;
                        for (size_t element = first; element < last; ++element) {
                            freshOperators.elementsPerGroup[group].push_back(element);
                        }
                        freshOperators.cellsPerGroup[group].insert(freshOperators.cellsPerGroup[group].end(), cellsPerTurn[turnIndex].begin(), cellsPerTurn[turnIndex].end());
                    }
                }
            }
            // The preconditioner's blocks are pairs within a group: the operators evaluate most of them (their near blocks are
            // dense), so each entry of a group pair is kept as it is evaluated and the blocks take it from there.
            const size_t numberGroups = freshOperators.elementsPerGroup.size();
            constexpr size_t noGroup = std::numeric_limits<size_t>::max();
            std::vector<size_t> groupPerElement(numberElements, noGroup);
            std::vector<size_t> slotPerElement(numberElements, 0);
            std::vector<size_t> groupPerCell(numberCells, noGroup);
            std::vector<size_t> slotPerCell(numberCells, 0);
            for (size_t group = 0; group < numberGroups; ++group) {
                for (size_t slot = 0; slot < freshOperators.elementsPerGroup[group].size(); ++slot) {
                    groupPerElement[freshOperators.elementsPerGroup[group][slot]] = group;
                    slotPerElement[freshOperators.elementsPerGroup[group][slot]] = slot;
                }
                for (size_t slot = 0; slot < freshOperators.cellsPerGroup[group].size(); ++slot) {
                    groupPerCell[freshOperators.cellsPerGroup[group][slot]] = group;
                    slotPerCell[freshOperators.cellsPerGroup[group][slot]] = slot;
                }
            }
            // Per group, row-major like the blocks: the value of each pair, and whether it was evaluated.
            struct GroupRecord {
                std::vector<double> values;
                std::vector<char> known;
                void resize(size_t size) {
                    values.assign(size, 0.0);
                    known.assign(size, 0);
                }
                void keep(size_t index, double value) {
                    values[index] = value;
                    known[index] = 1;
                }
            };
            std::vector<GroupRecord> potentialRecords(numberGroups);
            std::vector<GroupRecord> reactionPotentialRecords(numberGroups);
            std::vector<GroupRecord> fieldPerElementRecords(numberGroups);
            std::vector<GroupRecord> faceFieldRecords(numberGroups);     // face_field(cell, other, false)
            for (size_t group = 0; group < numberGroups; ++group) {
                const size_t groupElements = freshOperators.elementsPerGroup[group].size();
                const size_t groupCells = freshOperators.cellsPerGroup[group].size();
                potentialRecords[group].resize(groupElements * groupElements);
                reactionPotentialRecords[group].resize(groupElements * groupCells);
                fieldPerElementRecords[group].resize(groupCells * groupElements);
                faceFieldRecords[group].resize(groupCells * groupCells);
            }
            // The element potential is symmetric in a window's plane: each image is a reflection or a translation of its
            // conductor, so the mean log between a target and an image of a source is that between the source and the
            // same image of the target. A group pair already evaluated the other way round is taken from its record.
            // (Not in a round-post window, which divides by the target's radius, nor in a toroid's regions.)
            const bool symmetricPotential = !elementWindow && !toroidRegions.toroid;
            auto recorded_potential_entry = [&](size_t target, size_t source) {
                const size_t group = groupPerElement[target];
                if (symmetricPotential && group == groupPerElement[source]) {
                    const size_t transposed = slotPerElement[source] * freshOperators.elementsPerGroup[group].size() + slotPerElement[target];
                    if (potentialRecords[group].known[transposed]) {
                        const double reused = potentialRecords[group].values[transposed];
                        potentialRecords[group].keep(slotPerElement[target] * freshOperators.elementsPerGroup[group].size() + slotPerElement[source], reused);
                        return reused;
                    }
                }
                const double value = potential_entry(target, source);
                if (group == groupPerElement[source]) {
                    potentialRecords[group].keep(slotPerElement[target] * freshOperators.elementsPerGroup[group].size() + slotPerElement[source], value);
                }
                return value;
            };
            // An end piece has no face sheets: no potential per unit of its D, and its own field feeds no equation.
            auto recorded_reaction_potential_entry = [&](size_t target, size_t cell) {
                const double value = cellHasSheets[cell] ? reaction_potential_entry(target, cell) : 0.0;
                const size_t group = groupPerElement[target];
                if (group == groupPerCell[cell]) {
                    reactionPotentialRecords[group].keep(slotPerElement[target] * freshOperators.cellsPerGroup[group].size() + slotPerCell[cell], value);
                }
                return value;
            };
            auto recorded_field_per_element_entry = [&](size_t cell, size_t source) {
                const double value = cellHasSheets[cell] ? field_per_element_entry(cell, source) : 0.0;
                const size_t group = groupPerCell[cell];
                if (group == groupPerElement[source]) {
                    fieldPerElementRecords[group].keep(slotPerCell[cell] * freshOperators.elementsPerGroup[group].size() + slotPerElement[source], value);
                }
                return value;
            };
            auto recorded_face_field = [&](size_t cell, size_t other) {
                const double value = cellHasSheets[cell] && cellHasSheets[other] ? face_field(cell, other) : 0.0;
                const size_t group = groupPerCell[cell];
                if (group == groupPerCell[other]) {
                    faceFieldRecords[group].keep(slotPerCell[cell] * freshOperators.cellsPerGroup[group].size() + slotPerCell[other], value);
                }
                return value;
            };
            // Every kernel below is gated by toroidRegions.reaches, so it changes form with the point's region or window.
            const HierarchicalMatrix::PointForm form = [&](const std::array<double, 2>& point) { return toroidRegions.form_at(point); };
            // Which entries depend on nothing but their pair (HierarchicalMatrix::EntryPurity), so that the parts of the
            // operators made of them can be built on several threads. Every one in a round-post window once its references
            // are all read (read_round_post_references), and none when one could not be read (it is read where first
            // needed); none in the symmetric potential (a pair takes its transpose's value when that was evaluated first); in
            // the element potential, not a pair that goes through conductorMeanLog (the first of a relative geometry in the
            // build's order gives the value for all): a target of an axis-aligned rectangle and a source with such a
            // rectangle among its conductor's terms.
            const bool roundPostPure = elementWindow && read_round_post_references();
            auto every_entry_pure = [](size_t rows, size_t columns) {
                return HierarchicalMatrix::EntryPurity{std::vector<char>(rows, 0), std::vector<char>(columns, 0)};
            };
            std::optional<HierarchicalMatrix::EntryPurity> potentialPurity;
            if (roundPostPure) {
                potentialPurity = every_entry_pure(numberElements, numberElements);
            }
            else if (!elementWindow && !symmetricPotential) {
                potentialPurity.emplace();
                potentialPurity->impureRows.assign(numberElements, 0);
                potentialPurity->impureColumns.assign(numberElements, 0);
                for (size_t element = 0; element < numberElements; ++element) {
                    const auto& section = elements[element].section;
                    potentialPurity->impureRows[element] = !section.round && section.angle == 0;
                    for (size_t k = 0; k < elements[element].images.size(); ++k) {
                        const auto& image = elements[element].images[k].first;
                        const bool conductor = elements[element].isImage.empty() ? !imageFlagsPerTurn[elements[element].turnIndex].at(k) : !elements[element].isImage[k];
                        if (conductor && !image.round && image.angle == 0) {
                            potentialPurity->impureColumns[element] = 1;
                        }
                    }
                }
            }
            freshOperators.elementPotential = HierarchicalMatrix(elementPoints, elementPoints, recorded_potential_entry, splitOperatorTolerance, form, potentialPurity);
            freshOperators.sheetCells.clear();
            for (size_t cell = 0; cell < numberCells; ++cell) {
                if (cellHasSheets[cell]) {
                    freshOperators.sheetCells.push_back(cell);
                }
            }
            const auto& sheetCells = freshOperators.sheetCells;
            std::vector<std::array<double, 2>> sheetCellPoints;
            for (size_t cell : sheetCells) {
                sheetCellPoints.push_back(cellPoints[cell]);
            }
            std::optional<HierarchicalMatrix::EntryPurity> reactionPotentialPurity;
            if (!elementWindow || roundPostPure) {
                reactionPotentialPurity = every_entry_pure(numberElements, sheetCellPoints.size());
            }
            freshOperators.elementReactionPotential = HierarchicalMatrix(
                elementPoints, sheetCellPoints, [&](size_t target, size_t sheet) { return recorded_reaction_potential_entry(target, sheetCells[sheet]); },
                splitOperatorTolerance, form, reactionPotentialPurity);
            freshOperators.cellFieldPerElement = HierarchicalMatrix(
                sheetCellPoints, elementPoints, [&](size_t sheet, size_t source) { return recorded_field_per_element_entry(sheetCells[sheet], source); },
                splitOperatorTolerance, form, every_entry_pure(sheetCellPoints.size(), numberElements));
            freshOperators.cellFieldPerReaction = HierarchicalMatrix(
                sheetCellPoints, sheetCellPoints, [&](size_t sheet, size_t other) { return recorded_face_field(sheetCells[sheet], sheetCells[other]); },
                splitOperatorTolerance, form, every_entry_pure(sheetCellPoints.size(), sheetCellPoints.size()));
            freshOperators.potentialPerGroup.assign(numberGroups, {});
            freshOperators.reactionPotentialPerGroup.assign(numberGroups, {});
            freshOperators.fieldPerElementPerGroup.assign(numberGroups, {});
            freshOperators.fieldPerReactionPerGroup.assign(numberGroups, {});
            for (size_t group = 0; group < numberGroups; ++group) {
                const size_t groupElements = freshOperators.elementsPerGroup[group].size();
                const size_t groupCells = freshOperators.cellsPerGroup[group].size();
                freshOperators.potentialPerGroup[group].assign(groupElements * groupElements, 0.0);
                freshOperators.reactionPotentialPerGroup[group].assign(groupElements * groupCells, 0.0);
                freshOperators.fieldPerElementPerGroup[group].assign(groupCells * groupElements, 0.0);
                freshOperators.fieldPerReactionPerGroup[group].assign(groupCells * groupCells, 0.0);
            }
            // An entry the operators did not evaluate is evaluated here (a group pair in one of their low-rank blocks). The
            // entries whose value depends on the order they are evaluated in, or that write what another reads (the element
            // potential's impure pairs, see potentialPurity, and in a round-post window whose references were not all read
            // the reaction potential), are evaluated first, here, group after group in the order below; then the groups' other entries, each group on a
            // thread of the team. Of the entries that throw, the first in that order throws, as when all are evaluated in it.
            const bool reactionPotentialImpure = elementWindow && !roundPostPure;
            auto potential_impure = [&](size_t target, size_t source) {
                return !potentialPurity || (potentialPurity->impureRows[target] && potentialPurity->impureColumns[source]);
            };
            struct GroupFailure {
                size_t position = std::numeric_limits<size_t>::max();  // in the group's order below
                std::exception_ptr thrown;
            };
            // Walks a group's entries in order and evaluates those not known that are impure (`impure` true) or pure; stops at
            // the first that throws.
            auto fill_group = [&](size_t group, bool impure, GroupFailure& failure) {
                const auto& groupElements = freshOperators.elementsPerGroup[group];
                const auto& cells = freshOperators.cellsPerGroup[group];
                auto& potential = freshOperators.potentialPerGroup[group];
                auto& reactionPotential = freshOperators.reactionPotentialPerGroup[group];
                auto& fieldPerElement = freshOperators.fieldPerElementPerGroup[group];
                auto& fieldPerReaction = freshOperators.fieldPerReactionPerGroup[group];
                size_t position = 0;
                try {
                    size_t potentialIndex = 0;
                    size_t reactionIndex = 0;
                    for (size_t target : groupElements) {
                        for (size_t source : groupElements) {
                            const size_t index = potentialIndex++;
                            if (potentialRecords[group].known[index]) {
                                if (!impure) {
                                    potential[index] = potentialRecords[group].values[index];
                                }
                            }
                            else if (potential_impure(target, source) == impure) {
                                potential[index] = potential_entry(target, source);
                            }
                            ++position;
                        }
                        for (size_t cell : cells) {
                            const size_t index = reactionIndex++;
                            if (reactionPotentialRecords[group].known[index]) {
                                if (!impure) {
                                    reactionPotential[index] = reactionPotentialRecords[group].values[index];
                                }
                            }
                            else if (reactionPotentialImpure == impure) {
                                reactionPotential[index] = cellHasSheets[cell] ? reaction_potential_entry(target, cell) : 0.0;
                            }
                            ++position;
                        }
                    }
                    if (impure) {
                        return;  // the fields are pure
                    }
                    size_t fieldIndex = 0;
                    size_t faceIndex = 0;
                    for (size_t cell : cells) {
                        for (size_t source : groupElements) {
                            const size_t index = fieldIndex++;
                            fieldPerElement[index] = fieldPerElementRecords[group].known[index] ? fieldPerElementRecords[group].values[index]
                                                                                                : (cellHasSheets[cell] ? field_per_element_entry(cell, source) : 0.0);
                            ++position;
                        }
                        for (size_t other : cells) {
                            // The face sheets of `other`, its own turn's included.
                            const size_t index = faceIndex++;
                            fieldPerReaction[index] = faceFieldRecords[group].known[index] ? faceFieldRecords[group].values[index]
                                                                                           : (cellHasSheets[cell] && cellHasSheets[other] ? face_field(cell, other) : 0.0);
                            ++position;
                        }
                    }
                }
                catch (...) {
                    failure.position = position;
                    failure.thrown = std::current_exception();
                }
            };
            std::vector<GroupFailure> impureFailures(numberGroups);
            for (size_t group = 0; group < numberGroups; ++group) {
                fill_group(group, true, impureFailures[group]);
                if (impureFailures[group].thrown) {
                    break;  // nothing after it is evaluated in order
                }
            }
            std::vector<GroupFailure> pureFailures(numberGroups);
            size_t groupEntries = 0;
            for (size_t group = 0; group < numberGroups; ++group) {
                const size_t groupElements = freshOperators.elementsPerGroup[group].size();
                const size_t groupCells = freshOperators.cellsPerGroup[group].size();
                groupEntries += (groupElements + groupCells) * (groupElements + groupCells);
            }
            if (groupEntries >= SharedBuildTasks::minimumSharedEntries) {
                SharedBuildTasks::run_each(numberGroups, [&](size_t group) { fill_group(group, false, pureFailures[group]); });
            }
            else {
                for (size_t group = 0; group < numberGroups; ++group) {
                    fill_group(group, false, pureFailures[group]);
                }
            }
            for (size_t group = 0; group < numberGroups; ++group) {
                const GroupFailure* first = nullptr;
                for (const auto* failure : {&impureFailures[group], &pureFailures[group]}) {
                    if (failure->thrown && (!first || failure->position < first->position)) {
                        first = failure;
                    }
                }
                if (first) {
                    std::rethrow_exception(first->thrown);
                }
            }
            if (const size_t values = freshOperators.stored_values() + geometryKey.size(); values <= maximumCachedOperatorValues) {
                cachedOperators = std::make_shared<const SplitOperators>(std::move(freshOperators));
                operators = cachedOperators.get();
                operatorCache.keep(std::move(geometryKey), cachedOperators, values, {design_of(turns), split.solvedAtAmbient});
            }
            else {
                operators = &freshOperators;
            }
        }
    }

    // The windings' harmonic currents, matched BY HARMONIC ORDER. MAS prunes each winding's harmonics list on its own, so a
    // list index names different harmonics in different windings (bug_nan: index 3 = 400 kHz in one winding, 300 kHz in
    // another); the identity of a harmonic is its order k = f / f_1, f_1 the operating point's fundamental, the lowest
    // frequency any winding lists. A listed frequency is k f_1 up to how its list was built (MKF takes a signal's period
    // from its waveform's time span when no frequency is given: bug_nan's primary waveform, 0.25% short of the
    // secondaries' period, lists its fundamental at 100250.6 Hz against their 100 kHz), so k is the nearest integer. An
    // entry more than a quarter order from every multiple of f_1, or two entries of one list on the same order, are no
    // harmonics of one period and throw. A winding with no entry at an order carries no current there (exactly zero).
    const auto& excitations = operatingPoint.get_excitations_per_winding();
    if (excitations.size() < numberWindings) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            (operatingPoint.get_name() ? "Operating point '" + operatingPoint.get_name().value() + "'" : std::string("The operating point")) +
            " has " + std::to_string(excitations.size()) + (excitations.size() == 1 ? " excitation" : " excitations") + ", but the magnetic has " +
            std::to_string(numberWindings) + " windings: the current of each winding is needed to split it between its parallels. "
            "Give each winding its excitation in that operating point");
    }
    std::vector<Harmonics> harmonicsPerWinding;
    double fundamentalFrequency = 0;
    for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
        auto current = excitations[windingIndex].get_current();
        if (!current || !current->get_harmonics()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Parallel current split: the current of winding " + std::to_string(windingIndex) + " has no harmonics");
        }
        harmonicsPerWinding.push_back(current->get_harmonics().value());
        for (double frequency : harmonicsPerWinding.back().get_frequencies()) {
            if (frequency > 0 && (fundamentalFrequency == 0 || frequency < fundamentalFrequency)) {
                fundamentalFrequency = frequency;
            }
        }
    }
    struct OrderEntry { double amplitude; double frequency; };
    std::vector<std::map<int64_t, OrderEntry>> entryPerOrderPerWinding(numberWindings);
    auto order_of = [&](double frequency) {
        const double ratio = frequency / fundamentalFrequency;
        const auto order = static_cast<int64_t>(std::llround(ratio));
        if (!(fundamentalFrequency > 0) || std::abs(ratio - static_cast<double>(order)) > 0.25) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Parallel current split: a harmonic at " + std::to_string(frequency) +
                                        " Hz is no multiple of the operating point's fundamental " + std::to_string(fundamentalFrequency) + " Hz");
        }
        return order;
    };
    for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
        const auto frequencies = harmonicsPerWinding[windingIndex].get_frequencies();
        const auto amplitudes = harmonicsPerWinding[windingIndex].get_amplitudes();
        for (size_t harmonicIndex = 0; harmonicIndex < frequencies.size() && harmonicIndex < amplitudes.size(); ++harmonicIndex) {
            if (!(frequencies[harmonicIndex] > 0)) {
                continue;  // DC splits by resistance
            }
            auto order = order_of(frequencies[harmonicIndex]);
            if (entryPerOrderPerWinding[windingIndex].count(order)) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "Parallel current split: winding " + std::to_string(windingIndex) + " lists harmonic " +
                                            std::to_string(order) + " of " + std::to_string(fundamentalFrequency) + " Hz twice");
            }
            entryPerOrderPerWinding[windingIndex][order] = OrderEntry{amplitudes[harmonicIndex], frequencies[harmonicIndex]};
        }
    }
    // The harmonics the loss and field models resolve, with the threshold they prune with: the field's common harmonics
    // (an index there is read in every winding that has it) and the skin model's pruned ones.
    std::set<int64_t> resolvedOrders;
    for (double frequency : split_resolved_harmonic_frequencies(magnetic.get_coil(), operatingPoint, settings.get_winding_losses_harmonic_tolerance())) {
        resolvedOrders.insert(order_of(frequency));
    }

    // Each winding's complex current at a harmonic is its MAS amplitude a (the amplitude the field mesher and the loss
    // models use) on the phase of its waveform's phasor P there (CoilMesher::calculate_harmonic_phasor: 2 c_k from the
    // same Fourier coefficients MKF's harmonics come from, ABT #1880), rotated to the gauge winding's phase like the field
    // mesher does. Harmonics MKF computed from this waveform give |P| = a exactly. A harmonics list that came from
    // elsewhere can disagree with the waveform (before #1880 the phasor was a second, resampled DFT: on
    // Test_Resistance_Matrix's pure sinusoid the two differed by 4e-3 A on the 1 A fundamental). An entry whose amplitude
    // does not exceed that winding's disagreement (|a - |P|| on its largest harmonic) is not resolved by its waveform:
    // its current is the waveform's own phasor P, which needs no phase. An entry zero both in the list and in the waveform
    // (WaveformProcessor::is_zero_harmonic, ABT #1880) carries no current. A resolved entry the waveform does not contain throws.
    std::vector<double> transformDisagreementPerWinding(numberWindings, 0.0);
    // Each winding's current Fourier series, computed once, on first use (as CoilMesher::calculate_harmonic_phasor takes it).
    std::vector<std::optional<WaveformProcessor::FourierSeries>> seriesPerWinding(numberWindings);
    auto series_of = [&](size_t windingIndex) -> const WaveformProcessor::FourierSeries& {
        if (!seriesPerWinding[windingIndex]) {
            seriesPerWinding[windingIndex] = WaveformProcessor::calculate_waveform_fourier_series(excitations[windingIndex].get_current()->get_waveform().value(),
                                                                                                  excitations[windingIndex].get_frequency(),
                                                                                                  settings.get_inputs_number_points_sampled_waveforms());
        }
        return seriesPerWinding[windingIndex].value();
    };
    for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
        auto current = excitations[windingIndex].get_current();
        const OrderEntry* largest = nullptr;
        for (const auto& [order, entry] : entryPerOrderPerWinding[windingIndex]) {
            if (!largest || entry.amplitude > largest->amplitude) {
                largest = &entry;
            }
        }
        if (!largest || largest->amplitude == 0) {
            continue;
        }
        if (!current->get_waveform()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Parallel current split: the current of winding " + std::to_string(windingIndex) +
                                        " has harmonics but no waveform to take their phases from");
        }
        auto phasor = WaveformProcessor::calculate_harmonic_phasor(series_of(windingIndex), excitations[windingIndex].get_frequency(), largest->frequency);
        transformDisagreementPerWinding[windingIndex] = std::abs(std::abs(phasor) - largest->amplitude);
    }
    const size_t referenceWindingIndex = CoilMesher::get_reference_winding_index(coil);

    const size_t size = numberStrands + numberWindings;
    // With width cells, the harmonics are solved after this loop, several at a time (they share the operators' products).
    struct PendingFlatHarmonic {
        double frequency;
        std::vector<double> listedFrequencies;
        std::vector<std::complex<double>> windingCurrent;
        std::vector<bool> zeroHarmonicPerWinding;
    };
    std::vector<PendingFlatHarmonic> pendingFlatHarmonics;
    for (auto order : resolvedOrders) {
        std::vector<std::complex<double>> windingCurrent(numberWindings, 0.0);
        std::vector<bool> excitedPerWinding(numberWindings, false);
        bool anyZeroHarmonic = false;
        std::vector<bool> zeroHarmonicPerWinding(numberWindings, false);
        std::vector<double> listedFrequencies;
        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
            auto found = entryPerOrderPerWinding[windingIndex].find(order);
            if (found == entryPerOrderPerWinding[windingIndex].end()) {
                continue;
            }
            const auto& entry = found->second;
            listedFrequencies.push_back(entry.frequency);
            if (entry.amplitude == 0) {
                // Listed as exactly zero: it carries no current, but the field and loss models still resolve this harmonic
                // (a DC-only operating point lists its whole AC grid at 0 A), so it gets the zero split, like ABT #1880's.
                anyZeroHarmonic = true;
                zeroHarmonicPerWinding[windingIndex] = true;
                continue;
            }
            auto phasor = WaveformProcessor::calculate_harmonic_phasor(series_of(windingIndex), excitations[windingIndex].get_frequency(), entry.frequency);
            if (WaveformProcessor::is_zero_harmonic(series_of(windingIndex), entry.amplitude, phasor)) {
                anyZeroHarmonic = true;
                zeroHarmonicPerWinding[windingIndex] = true;
                continue;  // zero in the list and in the waveform: its current is the zero phasor, it has no phase (ABT #1880)
            }
            const bool resolved = entry.amplitude > transformDisagreementPerWinding[windingIndex];
            if (resolved && !(std::abs(phasor) >= WaveformProcessor::harmonicConsistencyTolerance * entry.amplitude)) {
                std::ostringstream message;
                message << std::setprecision(6) << "Parallel current split: MAS harmonics list a component of " << entry.amplitude << " A at "
                        << entry.frequency << " Hz that the current waveform of winding " << windingIndex << " does not contain (its Fourier amplitude there is "
                        << std::abs(phasor) << " A)";
                throw InvalidInputException(ErrorCode::INVALID_INPUT, message.str());
            }
            windingCurrent[windingIndex] = resolved ? entry.amplitude * phasor / std::abs(phasor) : phasor;
            excitedPerWinding[windingIndex] = true;
        }
        std::optional<size_t> gaugeWindingIndex;
        if (excitedPerWinding[referenceWindingIndex]) {
            gaugeWindingIndex = referenceWindingIndex;
        }
        else {
            for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                if (excitedPerWinding[windingIndex]) {
                    gaugeWindingIndex = windingIndex;
                    break;
                }
            }
        }
        if (!gaugeWindingIndex && !anyZeroHarmonic) {
            continue;  // no winding carries this harmonic
        }
        // Only zero harmonics (ABT #1880): every winding current is the zero phasor, and the split solved from it is the
        // zero split (the strands carry nothing), which the loss and field models read like any other.
        if (gaugeWindingIndex) {
            const std::complex<double> gauge = std::polar(1.0, -std::arg(windingCurrent[gaugeWindingIndex.value()]));
            for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                windingCurrent[windingIndex] *= gauge;
            }
        }
        const double frequency = static_cast<double>(order) * fundamentalFrequency;
        const double angularFrequency = 2 * std::numbers::pi * frequency;
        if (flatCells) {
            if (!(frequency > band->lowerBound && frequency <= band->upperBound)) {
                continue;  // another band's harmonic, solved on that band's cells
            }
            pendingFlatHarmonics.push_back(PendingFlatHarmonic{frequency, std::move(listedFrequencies), std::move(windingCurrent), std::move(zeroHarmonicPerWinding)});
            continue;
        }
        if (split.model == ParallelCurrentSplitModel::EQUAL) {
            std::vector<std::complex<double>> currentPerTurn(turns.size());
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                const size_t windingIndex = windingPerTurn[turnIndex];
                currentPerTurn[turnIndex] = windingCurrent[windingIndex] / static_cast<double>(coil.get_number_parallels(windingIndex));
            }
            split.frequencies.push_back(frequency);
            split.listedFrequenciesPerFrequency.push_back(std::move(listedFrequencies));
            split.currentPerTurnPerFrequency.push_back(std::move(currentPerTurn));
            split.currentPerWindingPerFrequency.push_back(std::move(windingCurrent));
            split.zeroHarmonicPerWindingPerFrequency.push_back(std::move(zeroHarmonicPerWinding));
            continue;
        }
        Eigen::MatrixXcd system = Eigen::MatrixXcd::Zero(size, size);
        Eigen::VectorXcd rightHandSide = Eigen::VectorXcd::Zero(size);
        for (size_t strand = 0; strand < numberStrands; ++strand) {
            for (size_t other = 0; other < numberStrands; ++other) {
                system(strand, other) = std::complex<double>(0, angularFrequency * strandInductance(strand, other));
            }
            system(strand, strand) += strandResistance[strand];
            system(strand, numberStrands + split.windingPerStrand[strand]) = -1.0;
            system(numberStrands + split.windingPerStrand[strand], strand) = 1.0;
        }
        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
            rightHandSide(numberStrands + windingIndex) = windingCurrent[windingIndex];
        }
        // RESISTIVE model: strandInductance is zero, so the system is R_s I_s = V_w, sum_s I_s = I_w: every strand
        // carries I_w G_s / sum G, its DC conductance share.
        Eigen::VectorXcd solution = system.partialPivLu().solve(rightHandSide);
        std::vector<std::complex<double>> currentPerTurn(turns.size());
        for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
            size_t windingIndex = windingPerTurn[turnIndex];
            // A winding of one strand carries exactly its own current.
            currentPerTurn[turnIndex] = coil.get_number_parallels(windingIndex) == 1 ? windingCurrent[windingIndex] : solution(split.strandPerTurn[turnIndex]);
            if (std::isnan(currentPerTurn[turnIndex].real()) || std::isnan(currentPerTurn[turnIndex].imag())) {
                throw NaNResultException("Parallel current split: NaN strand current at " + std::to_string(frequency) + " Hz");
            }
        }
        split.frequencies.push_back(frequency);
        split.listedFrequenciesPerFrequency.push_back(std::move(listedFrequencies));
        split.currentPerTurnPerFrequency.push_back(std::move(currentPerTurn));
        split.currentPerWindingPerFrequency.push_back(std::move(windingCurrent));
        split.zeroHarmonicPerWindingPerFrequency.push_back(std::move(zeroHarmonicPerWinding));
    }
    if (flatCells) {
        // Unknowns: J_e (elements), H_c (cells), E_t (turns), I_s (strands), V_w (windings).
        using Complex = std::complex<double>;
        const size_t numberElements = elements.size();
        const size_t numberTurns = turns.size();
        const size_t offsetField = numberElements;
        const size_t offsetTurn = offsetField + numberCells;
        const size_t offsetStrand = offsetTurn + numberTurns;
        // The strands' constraint groups: the strands of a winding share its voltage and their currents sum to its current; with
        // equal parallels (ABT #3578) every strand is a group of its own and carries its winding's current over its parallels.
        std::vector<size_t> groupPerStrand(numberStrands);
        std::vector<double> groupShare;
        std::vector<size_t> windingPerGroup;
        for (size_t strand = 0; strand < numberStrands; ++strand) {
            const size_t windingIndex = split.windingPerStrand[strand];
            if (split.equalParallels) {
                groupPerStrand[strand] = windingPerGroup.size();
                windingPerGroup.push_back(windingIndex);
                groupShare.push_back(1.0 / static_cast<double>(coil.get_number_parallels(windingIndex)));
            }
            else {
                groupPerStrand[strand] = windingIndex;
            }
        }
        if (!split.equalParallels) {
            for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                windingPerGroup.push_back(windingIndex);
                groupShare.push_back(1.0);
            }
        }
        const size_t numberGroups = windingPerGroup.size();
        const size_t offsetWinding = offsetStrand + numberStrands;
        const size_t fullSize = offsetWinding + numberGroups;
        // One harmonic's system: its reaction per cell, its row scaling and its factored preconditioner.
        struct FlatHarmonicSystem {
            std::complex<double> jOmega;
            std::vector<Complex> reactionPerField;
            std::vector<double> rowScale;
            std::unique_ptr<BorderedBlockLu> nearSolver;
            std::vector<Complex> currents;
            std::vector<Complex> reactions;
            std::vector<Complex> potentials;
            std::vector<Complex> fields;
        };
        auto reaction_per_field_at = [&](double frequency) {
            std::vector<Complex> reactionPerField(numberCells);
            std::vector<std::optional<double>> skinDepthPerWinding(numberWindings);  // one wire, so one skin depth, per winding
            for (size_t cell = 0; cell < numberCells; ++cell) {
                const auto& flat = flatTurnsOfBand[flatTurnPerCell[cell]];
                auto& windingSkinDepth = skinDepthPerWinding[windingPerTurn[flat.turnIndex]];
                if (!windingSkinDepth) {
                    windingSkinDepth = WindingSkinEffectLosses::calculate_skin_depth(wires[windingPerTurn[flat.turnIndex]], frequency, temperature);
                }
                const double skinDepth = windingSkinDepth.value();
                const std::complex<double> slab = std::complex<double>(1, 1) * flat.cellHeights.at(cellIndexPerGlobalCell[cell]) / (2 * skinDepth);  // a rounded end's cell is thinner
                // A slab whose faces carry H_s screens its inside to H_s tanh(s) / s on average: the face sheets, D / w = H_s - H
                // apart, hold D / w = (s coth s - 1) H with H the field inside, which counts the conductor's own sheets. The
                // relation held before, D = (1 - tanh(s) / s) w H with H from everything but its own sheets, is the same only
                // for a strip much wider than thick, whose own sheets put exactly D / w inside: a catalogue rectangular wire
                // (2-3.5:1) screened the field along its faces too weakly and its flux crossed the bars (ETD 49 stacks
                // 0.64x 2-D OMFEM, the field between their bars 0.56-0.77x; 0.79x and 0.92-0.97x with this relation).
                const std::complex<double> reaction = slab / std::tanh(slab) - 1.0;
                // The face sheets screen (see flat_face_sign).
                // An end piece has none: its current and its neighbours' resolve the thickness themselves (FlatTurnCells::cellScreened).
                reactionPerField[cell] = flat.cellScreened.at(cellIndexPerGlobalCell[cell]) ? -reaction * cellWidth[cell] : 0.0;
            }
            return reactionPerField;
        };
        // The systems solved: every harmonic, or with frequency interpolation (FlatTurnCells::frequencyInterpolationSamples)
        // the DC harmonic plus each winding's unit current at the log-spaced sample frequencies.
        std::vector<PendingFlatHarmonic> solveList;
        std::vector<std::optional<size_t>> solvedIndexPerHarmonic(pendingFlatHarmonics.size());
        std::vector<double> sampleFrequencies;
        // A harmonic no winding carries current at (only zero harmonics, ABT #1880) has the zero split: it is neither solved
        // nor counted, so it shapes neither the batches nor the interpolation's samples, and a listed zero harmonic gives
        // the same split, bit for bit, as an unlisted one.
        auto carries_current = [](const PendingFlatHarmonic& harmonic) {
            return std::any_of(harmonic.windingCurrent.begin(), harmonic.windingCurrent.end(), [](const std::complex<double>& current) { return current != 0.0; });
        };
        {
            const size_t samples = FlatTurnCells::frequencyInterpolationSamples;
            double minimumFrequency = std::numeric_limits<double>::max();
            double maximumFrequency = 0;
            size_t alternatingHarmonics = 0;
            for (const auto& harmonic : pendingFlatHarmonics) {
                if (harmonic.frequency > 0 && carries_current(harmonic)) {
                    ++alternatingHarmonics;
                    minimumFrequency = std::min(minimumFrequency, harmonic.frequency);
                    maximumFrequency = std::max(maximumFrequency, harmonic.frequency);
                }
            }
            if (samples != 0 && samples < 4) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "Width cells: frequency interpolation needs at least 4 samples (a not-a-knot spline), got " + std::to_string(samples));
            }
            const bool interpolate = samples != 0 && alternatingHarmonics > samples * numberWindings && maximumFrequency > minimumFrequency;
            for (size_t index = 0; index < pendingFlatHarmonics.size(); ++index) {
                if (!carries_current(pendingFlatHarmonics[index])) {
                    continue;
                }
                if (!interpolate || !(pendingFlatHarmonics[index].frequency > 0)) {
                    solvedIndexPerHarmonic[index] = solveList.size();
                    solveList.push_back(pendingFlatHarmonics[index]);
                }
            }
            if (interpolate) {
                for (size_t sample = 0; sample < samples; ++sample) {
                    const double frequency = minimumFrequency * std::pow(maximumFrequency / minimumFrequency, static_cast<double>(sample) / static_cast<double>(samples - 1));
                    sampleFrequencies.push_back(frequency);
                    for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                        std::vector<std::complex<double>> unitCurrent(numberWindings, 0.0);
                        unitCurrent[windingIndex] = 1.0;
                        solveList.push_back(PendingFlatHarmonic{frequency, {}, std::move(unitCurrent), std::vector<bool>(numberWindings, false)});
                    }
                }
            }
        }
        const size_t firstSample = solveList.size() - sampleFrequencies.size() * numberWindings;
        std::vector<std::vector<Complex>> solvedSolutions(solveList.size());
        for (size_t batchBegin = 0; batchBegin < solveList.size(); batchBegin += splitBatchHarmonics) {
            const size_t batchEnd = std::min(batchBegin + splitBatchHarmonics, solveList.size());
            const size_t batchSize = batchEnd - batchBegin;
            std::vector<FlatHarmonicSystem> systems(batchSize);
            std::vector<GmresPrecondition> preconditioners(batchSize);
            std::vector<std::vector<Complex>> rightHandSides(batchSize);
            for (size_t member = 0; member < batchSize; ++member) {
                const auto& harmonic = solveList[batchBegin + member];
                auto& system = systems[member];
                const double frequency = harmonic.frequency;
                const double angularFrequency = 2 * std::numbers::pi * frequency;
                system.jOmega = Complex(0, angularFrequency);
                const Complex jOmega = system.jOmega;
                // Per cell, D per unit of the field inside it.
                system.reactionPerField = reaction_per_field_at(frequency);
                const auto& reactionPerField = system.reactionPerField;
                // The system is solved by GMRES: its product goes through the operators, and its preconditioner is the
                // exact system with the coupling between groups of neighbouring turns left out (each group's own blocks,
                // the walls on them, and every circuit equation), factored block by block (BorderedBlockLu). The rows are
                // scaled by the largest entry each has there, so the residual weighs every equation alike. The harmonics of
                // a batch share one factorization, the middle one's, taken to each harmonic's own row scaling: a
                // preconditioner only steers the iterations, and neighbouring harmonics' are alike.
                const bool representative = member == batchSize / 2;
                if (representative) {
                    // Its blocks are the groups: their elements, their cells with face sheets and their turns. An end piece's
                    // cell feeds no equation and reads only itself; the strands and windings join the groups.
                    std::vector<std::vector<size_t>> blocks(operators->elementsPerGroup.size());
                    std::vector<size_t> singles;
                    for (size_t group = 0; group < blocks.size(); ++group) {
                        blocks[group] = operators->elementsPerGroup[group];
                        for (size_t cell : operators->cellsPerGroup[group]) {
                            (reactionPerField[cell] == 0.0 ? singles : blocks[group]).push_back(offsetField + cell);
                        }
                        for (size_t element : operators->elementsPerGroup[group]) {
                            if (element == firstElementPerTurn[elements[element].turnIndex]) {
                                blocks[group].push_back(offsetTurn + elements[element].turnIndex);
                            }
                        }
                    }
                    system.nearSolver = std::make_unique<BorderedBlockLu>(fullSize, blocks, singles);
                }
                auto& rowScale = system.rowScale;
                rowScale.assign(fullSize, 0.0);
                auto add = [&](size_t row, size_t column, Complex value) {
                    rowScale[row] = std::max(rowScale[row], std::abs(value));
                    if (representative) {
                        system.nearSolver->add(row, column, value);
                    }
                };
                for (size_t group = 0; group < operators->elementsPerGroup.size(); ++group) {
                    const auto& groupElements = operators->elementsPerGroup[group];
                    const auto& cells = operators->cellsPerGroup[group];
                    const size_t groupSize = groupElements.size();
                    const auto& potential = operators->potentialPerGroup[group];
                    const auto& reactionPotential = operators->reactionPotentialPerGroup[group];
                    const auto& fieldPerElement = operators->fieldPerElementPerGroup[group];
                    const auto& fieldPerReaction = operators->fieldPerReactionPerGroup[group];
                    for (size_t i = 0; i < groupSize; ++i) {
                        const size_t row = groupElements[i];
                        for (size_t j = 0; j < groupSize; ++j) {
                            Complex value = jOmega * (potential[i * groupSize + j] + wallPotentialPerElement[row]);
                            if (multiWindowFrame && wallGroupPerElement[groupElements[j]]) {
                                const size_t group = wallGroupPerElement[groupElements[j]].value();
                                value += jOmega * wallPotentialPerElementPerWinding[row][group] * wallScalePerWinding[group];
                            }
                            if (i == j) {
                                value += elements[row].resistancePerLength;
                            }
                            add(row, groupElements[j], value);
                        }
                        for (size_t k = 0; k < cells.size(); ++k) {
                            if (reactionPerField[cells[k]] == 0.0) {
                                continue;  // an end piece: no face sheets
                            }
                            add(row, offsetField + cells[k], jOmega * reactionPotential[i * cells.size() + k] * reactionPerField[cells[k]]);
                        }
                        add(row, offsetTurn + elements[row].turnIndex, Complex(-1.0));
                    }
                    for (size_t k = 0; k < cells.size(); ++k) {
                        const size_t row = offsetField + cells[k];
                        if (reactionPerField[cells[k]] == 0.0) {
                            // An end piece's field feeds no equation (it has no face sheets): only its own diagonal.
                            add(row, row, Complex(1.0));
                            continue;
                        }
                        for (size_t j = 0; j < groupSize; ++j) {
                            double wallField = wallFieldPerCell[cells[k]];
                            if (multiWindowFrame && wallGroupPerElement[groupElements[j]]) {
                                const size_t group = wallGroupPerElement[groupElements[j]].value();
                                wallField += wallFieldPerCellPerWinding[cells[k]][group] * wallScalePerWinding[group];
                            }
                            add(row, groupElements[j], Complex(-(fieldPerElement[k * groupSize + j] + wallField)));
                        }
                        for (size_t l = 0; l < cells.size(); ++l) {
                            if (k != l && reactionPerField[cells[l]] == 0.0) {
                                continue;
                            }
                            Complex value = -fieldPerReaction[k * cells.size() + l] * reactionPerField[cells[l]];
                            if (k == l) {
                                value += 1.0;
                            }
                            add(row, offsetField + cells[l], value);
                        }
                    }
                }
                for (size_t turnIndex = 0; turnIndex < numberTurns; ++turnIndex) {
                    const size_t first = firstElementPerTurn[turnIndex];
                    const size_t last = turnIndex + 1 < numberTurns ? firstElementPerTurn[turnIndex + 1] : numberElements;
                    const size_t row = offsetTurn + turnIndex;
                    for (size_t element = first; element < last; ++element) {
                        add(row, element, Complex(1.0));
                    }
                    const double direction = directionPerTurn[turnIndex];
                    add(row, offsetStrand + split.strandPerTurn[turnIndex], Complex(-direction));
                    add(offsetStrand + split.strandPerTurn[turnIndex], offsetTurn + turnIndex, Complex(turns[turnIndex].get_length() * direction));
                }
                for (size_t strand = 0; strand < numberStrands; ++strand) {
                    add(offsetStrand + strand, offsetStrand + strand, Complex(strandConnectionResistance[strand]));
                    add(offsetStrand + strand, offsetWinding + groupPerStrand[strand], Complex(-1.0));
                    add(offsetWinding + groupPerStrand[strand], offsetStrand + strand, Complex(1.0));
                }
                for (size_t row = 0; row < fullSize; ++row) {
                    if (!(rowScale[row] > 0) || !std::isfinite(rowScale[row])) {
                        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: an equation of the split has no finite entry");
                    }
                    rowScale[row] = 1.0 / rowScale[row];
                }
                if (representative) {
                    system.nearSolver->scale_rows(rowScale);
                    if (!system.nearSolver->factorize()) {
                        throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: the split's preconditioner is singular");
                    }
                }
                system.currents.resize(numberElements);
                system.reactions.resize(numberCells);
                system.potentials.resize(numberElements);
                system.fields.resize(numberCells);
                rightHandSides[member].assign(fullSize, 0.0);
                for (size_t group = 0; group < numberGroups; ++group) {
                    rightHandSides[member][offsetWinding + group] = harmonic.windingCurrent[windingPerGroup[group]] * groupShare[group] * rowScale[offsetWinding + group];
                }
            }
            {
                const auto& shared = systems[batchSize / 2];
                const auto* nearSolver = shared.nearSolver.get();
                const auto* sharedScale = &shared.rowScale;
                for (size_t member = 0; member < batchSize; ++member) {
                    const auto* ownScale = &systems[member].rowScale;
                    const bool own = member == batchSize / 2;
                    // With rows scaled by S_own instead of S_shared, the factored system is S_own S_shared^-1 M.
                    preconditioners[member] = [nearSolver, fullSize, sharedScale, ownScale, own](const std::vector<Complex>& residual, std::vector<Complex>& result) {
                        std::vector<Complex> scaled(fullSize);
                        for (size_t row = 0; row < fullSize; ++row) {
                            scaled[row] = own ? residual[row] : residual[row] * ((*sharedScale)[row] / (*ownScale)[row]);
                        }
                        nearSolver->solve(scaled, result);
                    };
                }
            }
            std::vector<const std::vector<Complex>*> currentsBatch;
            std::vector<const std::vector<Complex>*> reactionsBatch;
            std::vector<std::vector<Complex>*> potentialsBatch;
            std::vector<std::vector<Complex>*> fieldsBatch;
            auto apply = [&](const std::vector<size_t>& members, const std::vector<const std::vector<Complex>*>& inputs, const std::vector<std::vector<Complex>*>& outputs) {
                currentsBatch.clear();
                reactionsBatch.clear();
                potentialsBatch.clear();
                fieldsBatch.clear();
                std::vector<Complex> totalCurrents(members.size(), 0.0);
                // Multi-window: per winding, its current as its walls read it (its elements in its reference window).
                std::vector<std::vector<Complex>> wallCurrentsPerWinding(members.size(), std::vector<Complex>(multiWindowFrame ? numberWindings : 0, 0.0));
                for (size_t index = 0; index < members.size(); ++index) {
                    auto& system = systems[members[index]];
                    const auto& x = *inputs[index];
                    for (size_t element = 0; element < numberElements; ++element) {
                        system.currents[element] = x[element];
                        totalCurrents[index] += x[element];
                        if (multiWindowFrame && wallGroupPerElement[element]) {
                            wallCurrentsPerWinding[index][wallGroupPerElement[element].value()] += x[element];
                        }
                    }
                    for (size_t windingIndex = 0; windingIndex < wallCurrentsPerWinding[index].size(); ++windingIndex) {
                        wallCurrentsPerWinding[index][windingIndex] *= wallScalePerWinding[windingIndex];
                    }
                    for (size_t cell = 0; cell < numberCells; ++cell) {
                        system.reactions[cell] = system.reactionPerField[cell] * x[offsetField + cell];
                    }
                    std::fill(system.potentials.begin(), system.potentials.end(), Complex(0));
                    std::fill(system.fields.begin(), system.fields.end(), Complex(0));
                    currentsBatch.push_back(&system.currents);
                    reactionsBatch.push_back(&system.reactions);
                    potentialsBatch.push_back(&system.potentials);
                    fieldsBatch.push_back(&system.fields);
                }
                operators->elementPotential.multiply_add_batch(currentsBatch, potentialsBatch);
                // The cell operators run over the cells with face sheets (SplitOperators::sheetCells): gather, apply, scatter.
                const auto& sheetCells = operators->sheetCells;
                std::vector<std::vector<Complex>> sheetReactions(members.size(), std::vector<Complex>(sheetCells.size()));
                std::vector<std::vector<Complex>> sheetFields(members.size(), std::vector<Complex>(sheetCells.size(), Complex(0)));
                std::vector<const std::vector<Complex>*> sheetReactionsBatch;
                std::vector<std::vector<Complex>*> sheetFieldsBatch;
                for (size_t index = 0; index < members.size(); ++index) {
                    for (size_t sheet = 0; sheet < sheetCells.size(); ++sheet) {
                        sheetReactions[index][sheet] = (*reactionsBatch[index])[sheetCells[sheet]];
                    }
                    sheetReactionsBatch.push_back(&sheetReactions[index]);
                    sheetFieldsBatch.push_back(&sheetFields[index]);
                }
                operators->elementReactionPotential.multiply_add_batch(sheetReactionsBatch, potentialsBatch);
                operators->cellFieldPerElement.multiply_add_batch(currentsBatch, sheetFieldsBatch);
                operators->cellFieldPerReaction.multiply_add_batch(sheetReactionsBatch, sheetFieldsBatch);
                for (size_t index = 0; index < members.size(); ++index) {
                    for (size_t sheet = 0; sheet < sheetCells.size(); ++sheet) {
                        (*fieldsBatch[index])[sheetCells[sheet]] += sheetFields[index][sheet];
                    }
                }
                for (size_t index = 0; index < members.size(); ++index) {
                    const auto& system = systems[members[index]];
                    const auto& x = *inputs[index];
                    auto& y = *outputs[index];
                    const Complex totalCurrent = totalCurrents[index];
                    for (size_t element = 0; element < numberElements; ++element) {
                        y[element] = system.jOmega * (system.potentials[element] + wallPotentialPerElement[element] * totalCurrent) +
                                     elements[element].resistancePerLength * x[element] - x[offsetTurn + elements[element].turnIndex];
                    }
                    for (size_t cell = 0; cell < numberCells; ++cell) {
                        y[offsetField + cell] = x[offsetField + cell] - system.fields[cell] - wallFieldPerCell[cell] * totalCurrent;
                    }
                }
                if (slotCorrection) {
                    // The pieces' currents from every element and face pair, then their potential and field: every member at
                    // once, so that each row of the pieces' coefficients is read from memory once for all of them.
                    const size_t numberPieces = slotCorrection->number_pieces();
                    std::vector<std::vector<Complex>> pieceCurrentsPerMember(members.size(), std::vector<Complex>(numberPieces, Complex(0)));
                    for (size_t element = 0; element < numberElements; ++element) {
                        const double* slotCurrents = slotCurrentsPerElement[element].data();
                        for (size_t index = 0; index < members.size(); ++index) {
                            const Complex current = (*inputs[index])[element];
                            Complex* pieceCurrents = pieceCurrentsPerMember[index].data();
                            for (size_t piece = 0; piece < numberPieces; ++piece) {
                                pieceCurrents[piece] += slotCurrents[piece] * current;
                            }
                        }
                    }
                    for (size_t cell = 0; cell < numberCells; ++cell) {
                        const double* slotCurrents = slotCurrentsPerReaction[cell].data();
                        for (size_t index = 0; index < members.size(); ++index) {
                            const Complex reaction = systems[members[index]].reactions[cell];
                            Complex* pieceCurrents = pieceCurrentsPerMember[index].data();
                            for (size_t piece = 0; piece < numberPieces; ++piece) {
                                pieceCurrents[piece] += slotCurrents[piece] * reaction;
                            }
                        }
                    }
                    for (size_t element = 0; element < numberElements; ++element) {
                        const double* slotPotentials = slotPotentialPerElement[element].data();
                        for (size_t index = 0; index < members.size(); ++index) {
                            const Complex* pieceCurrents = pieceCurrentsPerMember[index].data();
                            Complex potential(0);
                            for (size_t piece = 0; piece < numberPieces; ++piece) {
                                potential += slotPotentials[piece] * pieceCurrents[piece];
                            }
                            (*outputs[index])[element] += systems[members[index]].jOmega * potential;
                        }
                    }
                    for (size_t cell = 0; cell < numberCells; ++cell) {
                        const double* slotFields = slotFieldPerCell[cell].data();
                        for (size_t index = 0; index < members.size(); ++index) {
                            const Complex* pieceCurrents = pieceCurrentsPerMember[index].data();
                            Complex field(0);
                            for (size_t piece = 0; piece < numberPieces; ++piece) {
                                field += slotFields[piece] * pieceCurrents[piece];
                            }
                            (*outputs[index])[offsetField + cell] -= field;
                        }
                    }
                }
                for (size_t index = 0; index < members.size(); ++index) {
                    const auto& system = systems[members[index]];
                    const auto& x = *inputs[index];
                    auto& y = *outputs[index];
                    if (multiWindowFrame) {
                        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                            const Complex wallCurrent = wallCurrentsPerWinding[index][windingIndex];
                            for (size_t element = 0; element < numberElements; ++element) {
                                y[element] += system.jOmega * wallPotentialPerElementPerWinding[element][windingIndex] * wallCurrent;
                            }
                            for (size_t cell = 0; cell < numberCells; ++cell) {
                                y[offsetField + cell] -= wallFieldPerCellPerWinding[cell][windingIndex] * wallCurrent;
                            }
                        }
                    }
                    for (size_t row = offsetTurn; row < fullSize; ++row) {
                        y[row] = 0;
                    }
                    for (size_t element = 0; element < numberElements; ++element) {
                        y[offsetTurn + elements[element].turnIndex] += x[element];
                    }
                    for (size_t turnIndex = 0; turnIndex < numberTurns; ++turnIndex) {
                        const double direction = directionPerTurn[turnIndex];
                        const size_t strand = split.strandPerTurn[turnIndex];
                        y[offsetTurn + turnIndex] -= direction * x[offsetStrand + strand];
                        y[offsetStrand + strand] += turns[turnIndex].get_length() * direction * x[offsetTurn + turnIndex];
                    }
                    for (size_t strand = 0; strand < numberStrands; ++strand) {
                        y[offsetStrand + strand] += strandConnectionResistance[strand] * x[offsetStrand + strand] - x[offsetWinding + groupPerStrand[strand]];
                        y[offsetWinding + groupPerStrand[strand]] += x[offsetStrand + strand];
                    }
                    for (size_t row = 0; row < fullSize; ++row) {
                        y[row] *= system.rowScale[row];
                    }
                }
            };
            const auto solutions = solve_gmres_batch(apply, preconditioners, rightHandSides, splitSolveTolerance, splitSolveRestart, splitSolveMaximumIterations);
            for (size_t member = 0; member < batchSize; ++member) {
                solvedSolutions[batchBegin + member] = std::move(solutions[member]);
            }
        }
        // Not-a-knot cubic spline in log f through the samples: each sample's weight at a frequency (the spline is linear
        // in its data, so a harmonic's solution is the weighted sum of the samples' solutions).
        Eigen::MatrixXd secondDerivativePerSample;
        std::vector<double> logSampleFrequencies;
        if (!sampleFrequencies.empty()) {
            const size_t count = sampleFrequencies.size();
            for (double frequency : sampleFrequencies) {
                logSampleFrequencies.push_back(std::log(frequency));
            }
            std::vector<double> step(count - 1);
            for (size_t k = 0; k + 1 < count; ++k) {
                step[k] = logSampleFrequencies[k + 1] - logSampleFrequencies[k];
            }
            Eigen::MatrixXd conditions = Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(count), static_cast<Eigen::Index>(count));
            Eigen::MatrixXd data = Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(count), static_cast<Eigen::Index>(count));
            const auto at = [](size_t index) { return static_cast<Eigen::Index>(index); };
            // Not-a-knot: the third derivative is continuous at the second and the second-to-last samples.
            conditions(0, 0) = -1 / step[0];
            conditions(0, 1) = 1 / step[0] + 1 / step[1];
            conditions(0, 2) = -1 / step[1];
            conditions(at(count - 1), at(count - 3)) = -1 / step[count - 3];
            conditions(at(count - 1), at(count - 2)) = 1 / step[count - 3] + 1 / step[count - 2];
            conditions(at(count - 1), at(count - 1)) = -1 / step[count - 2];
            for (size_t k = 1; k + 1 < count; ++k) {
                conditions(at(k), at(k - 1)) = step[k - 1];
                conditions(at(k), at(k)) = 2 * (step[k - 1] + step[k]);
                conditions(at(k), at(k + 1)) = step[k];
                data(at(k), at(k + 1)) = 6 / step[k];
                data(at(k), at(k)) = -6 / step[k] - 6 / step[k - 1];
                data(at(k), at(k - 1)) = 6 / step[k - 1];
            }
            secondDerivativePerSample = conditions.partialPivLu().solve(data);
        }
        auto spline_weights = [&](double frequency) {
            const size_t count = sampleFrequencies.size();
            const auto& x = logSampleFrequencies;
            const double t = std::clamp(std::log(frequency), x.front(), x.back());
            size_t interval = 0;
            while (interval + 2 < count && t > x[interval + 1]) {
                ++interval;
            }
            const double h = x[interval + 1] - x[interval];
            const double a = x[interval + 1] - t;
            const double b = t - x[interval];
            Eigen::RowVectorXd linear = Eigen::RowVectorXd::Zero(static_cast<Eigen::Index>(count));
            Eigen::RowVectorXd curvature = Eigen::RowVectorXd::Zero(static_cast<Eigen::Index>(count));
            linear(static_cast<Eigen::Index>(interval)) = a / h;
            linear(static_cast<Eigen::Index>(interval + 1)) = b / h;
            curvature(static_cast<Eigen::Index>(interval)) = a * a * a / (6 * h) - h * a / 6;
            curvature(static_cast<Eigen::Index>(interval + 1)) = b * b * b / (6 * h) - h * b / 6;
            Eigen::RowVectorXd weights = linear + curvature * secondDerivativePerSample;
            return std::vector<double>(weights.data(), weights.data() + count);
        };
        for (size_t harmonicIndex = 0; harmonicIndex < pendingFlatHarmonics.size(); ++harmonicIndex) {
            auto& harmonic = pendingFlatHarmonics[harmonicIndex];
            const double frequency = harmonic.frequency;
            const auto reactionPerField = reaction_per_field_at(frequency);
            std::vector<Complex> interpolated;
            if (!solvedIndexPerHarmonic[harmonicIndex] && !carries_current(harmonic)) {
                interpolated.assign(fullSize, Complex(0));
            }
            else if (!solvedIndexPerHarmonic[harmonicIndex]) {
                interpolated.assign(fullSize, Complex(0));
                const auto weights = spline_weights(frequency);
                for (size_t sample = 0; sample < sampleFrequencies.size(); ++sample) {
                    for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
                        const Complex factor = weights[sample] * harmonic.windingCurrent[windingIndex];
                        if (factor == Complex(0)) {
                            continue;
                        }
                        const auto& sampleSolution = solvedSolutions[firstSample + sample * numberWindings + windingIndex];
                        for (size_t row = 0; row < fullSize; ++row) {
                            interpolated[row] += factor * sampleSolution[row];
                        }
                    }
                }
            }
            const auto& solution = solvedIndexPerHarmonic[harmonicIndex] ? solvedSolutions[solvedIndexPerHarmonic[harmonicIndex].value()] : interpolated;
            {
                std::vector<std::complex<double>> currentPerTurn(numberTurns);
                for (size_t turnIndex = 0; turnIndex < numberTurns; ++turnIndex) {
                    size_t windingIndex = windingPerTurn[turnIndex];
                    currentPerTurn[turnIndex] = coil.get_number_parallels(windingIndex) == 1 ? harmonic.windingCurrent[windingIndex] : solution[offsetStrand + split.strandPerTurn[turnIndex]];
                    if (std::isnan(currentPerTurn[turnIndex].real()) || std::isnan(currentPerTurn[turnIndex].imag())) {
                        throw NaNResultException("Parallel current split: NaN strand current at " + std::to_string(frequency) + " Hz");
                    }
                }
                std::vector<std::vector<std::complex<double>>> cellCurrent(flatTurnsOfBand.size());
                std::vector<std::vector<std::complex<double>>> cellField(flatTurnsOfBand.size());
                std::vector<std::vector<std::complex<double>>> cellReaction(flatTurnsOfBand.size());
                for (size_t element = 0; element < numberElements; ++element) {
                    if (!elements[element].globalCell) {
                        continue;
                    }
                    const size_t cell = elements[element].globalCell.value();
                    const size_t flatIndex = flatTurnPerCell[cell];
                    // The field it reports is the solved one, from every source its own sheets included, as the field step
                    // reads it at a cell sample (ABT #2528: the slab is fed the total field along its faces).
                    const std::complex<double> field = solution[offsetField + cell];
                    if (std::isnan(solution[element].real()) || std::isnan(solution[element].imag()) || std::isnan(field.real()) || std::isnan(field.imag())) {
                        throw NaNResultException("Width cells: NaN cell current or field at " + std::to_string(frequency) + " Hz");
                    }
                    cellCurrent[flatIndex].push_back(solution[element]);
                    cellField[flatIndex].push_back(field);
                    cellReaction[flatIndex].push_back(reactionPerField[cell] * solution[offsetField + cell]);
                }
                split.frequencies.push_back(frequency);
                split.listedFrequenciesPerFrequency.push_back(std::move(harmonic.listedFrequencies));
                split.currentPerTurnPerFrequency.push_back(std::move(currentPerTurn));
                split.currentPerWindingPerFrequency.push_back(std::move(harmonic.windingCurrent));
                split.zeroHarmonicPerWindingPerFrequency.push_back(std::move(harmonic.zeroHarmonicPerWinding));
                split.cellCurrentPerFrequency.push_back(std::move(cellCurrent));
                split.cellFieldPerFrequency.push_back(std::move(cellField));
                split.cellReactionPerFrequency.push_back(std::move(cellReaction));
                if (slotCorrection) {
                    // The cells' and face pairs' share of the pieces' currents (whole turns reach the field step through its turn sums).
                    std::vector<std::complex<double>> pieceCurrents(slotCorrection->number_pieces(), 0.0);
                    for (size_t element = 0; element < numberElements; ++element) {
                        if (!elements[element].globalCell) {
                            continue;
                        }
                        const size_t cell = elements[element].globalCell.value();
                        for (size_t piece = 0; piece < pieceCurrents.size(); ++piece) {
                            pieceCurrents[piece] += slotCurrentsPerElement[element][piece] * solution[element] +
                                                    slotCurrentsPerReaction[cell][piece] * reactionPerField[cell] * solution[offsetField + cell];
                        }
                    }
                    split.slotPieceCurrentFromCellsPerFrequency.push_back(std::move(pieceCurrents));
                }
            }
        }
    }
    if (ringModel || multiWindowFrame) {
        // Back to the coil's turns: a turn's strand and current are its first crossing's (both crossings carry them), and
        // its return crossing's cells are listed apart.
        std::vector<size_t> strandPerCoilTurn(coilTurns.size(), 0);
        for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
            if (crossingPerTurn[turnIndex] == 0) {
                strandPerCoilTurn[coilTurnPerTurn[turnIndex]] = split.strandPerTurn[turnIndex];
            }
        }
        split.strandPerTurn = std::move(strandPerCoilTurn);
        for (auto& currentPerTurn : split.currentPerTurnPerFrequency) {
            std::vector<std::complex<double>> currentPerCoilTurn(coilTurns.size(), 0.0);
            for (size_t turnIndex = 0; turnIndex < turns.size(); ++turnIndex) {
                if (crossingPerTurn[turnIndex] == 0) {
                    currentPerCoilTurn[coilTurnPerTurn[turnIndex]] = currentPerTurn.at(turnIndex);
                }
            }
            currentPerTurn = std::move(currentPerCoilTurn);
        }
        if (!flatTurnsOfBand.empty()) {
            split.flatTurnPerTurn.assign(coilTurns.size(), std::nullopt);
            split.returnFlatTurnPerTurn.assign(coilTurns.size(), std::nullopt);
            bool anyReturn = false;
            for (size_t flatIndex = 0; flatIndex < flatTurnsOfBand.size(); ++flatIndex) {
                auto& flat = flatTurnsOfBand[flatIndex];
                const size_t conductor = flat.turnIndex;
                flat.turnIndex = coilTurnPerTurn[conductor];
                if (crossingPerTurn[conductor] == 0) {
                    split.flatTurnPerTurn[flat.turnIndex] = flatIndex;
                }
                else {
                    split.returnFlatTurnPerTurn[flat.turnIndex] = flatIndex;
                    anyReturn = true;
                }
            }
            if (!anyReturn) {
                split.returnFlatTurnPerTurn.clear();
            }
            // A turn is resolved at both crossings or at neither (one wire).
            for (size_t coilTurnIndex = 0; coilTurnIndex < coilTurns.size(); ++coilTurnIndex) {
                if (anyReturn && coilTurns[coilTurnIndex].get_additional_coordinates() &&
                    split.flatTurnPerTurn[coilTurnIndex].has_value() != split.returnFlatTurnPerTurn[coilTurnIndex].has_value()) {
                    throw CalculationException(ErrorCode::CALCULATION_INVALID_RESULT, "Width cells: turn " + coilTurns[coilTurnIndex].get_name() +
                                               " was resolved at one crossing only");
                }
            }
        }
    }
    if (!flatTurnsOfBand.empty()) {
        split.flatTurnsPerGeometry.push_back(std::move(flatTurnsOfBand));
        split.geometryPerFrequency.assign(split.frequencies.size(), 0);
    }
    return split;
}

} // namespace OpenMagnetics
