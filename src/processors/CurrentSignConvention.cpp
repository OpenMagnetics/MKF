#include "processors/CurrentSignConvention.h"

#include "physical_models/MagnetizingInductance.h"
#include "processors/WaveformProcessor.h"
#include "processors/Inputs.h"
#include "support/Exceptions.h"
#include "support/MasAccess.h"
#include "support/Settings.h"
#include "support/Utils.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>

namespace OpenMagnetics {

namespace {

// The operating point reduced to what the verdict needs, all in A referred to the reference winding, per AC harmonic
// k = 1..K as peak phasors: a0 = the MAS reading's net current, d[j] = D_{w_j} = 2 N_{w_j} I_{w_j} / N_ref for the j-th
// non-primary winding, phi = the reference voltage's flux linkage V_k / (j w_k) (so I_F = phi / Lm).
// otherSideWindings are the non-primary windings the hand-over does not decide; the ones it reads into the dot are
// already added to a0 that way.
struct Prepared {
    CurrentSignConventionUnassessableReason reason = CurrentSignConventionUnassessableReason::NONE;
    std::vector<int8_t> directions;          // by isolation side and hand-over
    std::vector<size_t> handOverWindings;    // flyback outputs, decided by the hand-over
    std::vector<size_t> otherSideWindings;
    std::vector<double> primaryAmpereTurns;                 // P(t) on the conduction grid, referred to the reference winding
    std::vector<double> referenceVoltage;                   // the reference winding's voltage on the same grid
    std::vector<std::vector<double>> otherSideAmpereTurns;  // N_w i_w(t) as given, one per otherSideWindings
    std::vector<std::vector<bool>> otherSideConducting;     // one per otherSideWindings
    std::vector<std::complex<double>> primary;              // P's harmonics
    std::vector<std::complex<double>> a0;
    std::vector<std::vector<std::complex<double>>> d;
    std::vector<std::complex<double>> phi;
};

// <x, y> over the AC harmonics: the time average of x(t) y(t) for peak phasors (Parseval: sum Re(X conj(Y)) / 2).
double inner(const std::vector<std::complex<double>>& x, const std::vector<std::complex<double>>& y) {
    double sum = 0;
    for (size_t k = 0; k < x.size(); ++k) {
        sum += std::real(x[k] * std::conj(y[k]));
    }
    return sum / 2;
}

// A current that never reverses: its smaller excursion is within negligibleCurrentFraction of the larger one.
bool is_unidirectional(const std::vector<double>& values) {
    double maximum = 0;
    double minimum = 0;
    for (auto value : values) {
        maximum = std::max(maximum, value);
        minimum = std::min(minimum, value);
    }
    const double peak = std::max(maximum, -minimum);
    return peak > 0 && std::min(maximum, -minimum) <= Inputs::negligibleCurrentFraction * peak;
}

double sum_of(const std::vector<double>& values) {
    double sum = 0;
    for (auto value : values) {
        sum += value;
    }
    return sum;
}

// turnsPerWinding: any common scale; isolationSidePerWinding: the sides the field will apply the convention by.
Prepared prepare(const OperatingPoint& operatingPoint, const std::vector<double>& turnsPerWinding, const std::vector<IsolationSide>& isolationSidePerWinding) {
    using Reason = CurrentSignConventionUnassessableReason;
    Prepared prepared;
    const size_t numberWindings = turnsPerWinding.size();
    std::optional<size_t> referenceIndex;
    std::vector<size_t> nonPrimaryWindings;
    for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
        const bool primary = isolationSidePerWinding[windingIndex] == IsolationSide::PRIMARY;
        prepared.directions.push_back(primary ? int8_t(1) : int8_t(-1));
        if (!primary) {
            nonPrimaryWindings.push_back(windingIndex);
        }
        else if (!referenceIndex) {
            referenceIndex = windingIndex;
        }
    }
    auto unassessable = [&](Reason reason) {
        prepared.reason = reason;
        return prepared;
    };
    if (!referenceIndex) {
        return unassessable(Reason::NO_PRIMARY_SIDE_WINDING);
    }
    if (nonPrimaryWindings.empty()) {
        return unassessable(Reason::NO_OTHER_SIDE_WINDING);
    }
    for (auto turns : turnsPerWinding) {
        if (!std::isfinite(turns) || !(turns > 0)) {
            return unassessable(Reason::NO_TURNS);
        }
    }
    const auto& excitations = operatingPoint.get_excitations_per_winding();
    if (excitations.size() != numberWindings) {
        return unassessable(Reason::EXCITATION_COUNT_MISMATCH);
    }
    const double frequency = excitations[referenceIndex.value()].get_frequency();
    for (const auto& excitation : excitations) {
        const auto& current = mas_access::current_ref(excitation);
        if (!current || !mas_access::waveform_ref(current.value())) {
            return unassessable(Reason::NO_CURRENT_WAVEFORM);
        }
        if (excitation.get_frequency() != frequency) {
            return unassessable(Reason::DIFFERENT_FREQUENCIES);
        }
    }
    const double referenceTurns = turnsPerWinding[referenceIndex.value()];
    auto turnsRatio = [&](size_t windingIndex) { return turnsPerWinding[windingIndex] / referenceTurns; };

    // The hand-over (flux continuity) first: it needs the currents alone.
    const auto conduction = Inputs::calculate_winding_conduction(operatingPoint).value();
    const size_t gridPoints = conduction.currents[0].size();
    prepared.primaryAmpereTurns.assign(gridPoints, 0.0);
    std::vector<bool> primaryConducting(gridPoints, false);
    for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
        if (isolationSidePerWinding[windingIndex] == IsolationSide::PRIMARY) {
            for (size_t i = 0; i < gridPoints; ++i) {
                prepared.primaryAmpereTurns[i] += turnsRatio(windingIndex) * conduction.currents[windingIndex][i];
                primaryConducting[i] = primaryConducting[i] || conduction.conducting[windingIndex][i];
            }
        }
    }
    const bool primaryUnidirectional = is_unidirectional(prepared.primaryAmpereTurns);
    for (auto windingIndex : nonPrimaryWindings) {
        const auto& current = conduction.currents[windingIndex];
        const auto& conducting = conduction.conducting[windingIndex];
        size_t instants = 0;
        size_t sharedInstants = 0;
        for (size_t i = 0; i < gridPoints; ++i) {
            instants += conducting[i] ? 1 : 0;
            sharedInstants += conducting[i] && primaryConducting[i] ? 1 : 0;
        }
        if (primaryUnidirectional && is_unidirectional(current) &&
            static_cast<double>(sharedInstants) <= CurrentSignConvention::maximumHandOverOverlap * static_cast<double>(instants)) {
            prepared.handOverWindings.push_back(windingIndex);
            prepared.directions[windingIndex] = (sum_of(prepared.primaryAmpereTurns) > 0) == (sum_of(current) > 0) ? int8_t(1) : int8_t(-1);
        }
        else {
            prepared.otherSideWindings.push_back(windingIndex);
            prepared.otherSideAmpereTurns.push_back(current);
            for (auto& value : prepared.otherSideAmpereTurns.back()) {
                value *= turnsRatio(windingIndex);
            }
            prepared.otherSideConducting.push_back(conducting);
        }
    }
    if (prepared.otherSideWindings.empty()) {
        return prepared;  // every winding decided by the hand-over
    }

    const auto& voltage = mas_access::voltage_ref(excitations[referenceIndex.value()]);
    if (!voltage || !mas_access::waveform_ref(voltage.value())) {
        return unassessable(Reason::NO_REFERENCE_VOLTAGE_WAVEFORM);
    }
    // Every series from the same sampling the field takes its phasors from (CoilMesher::calculate_harmonic_phasor).
    const size_t numberPoints = Settings::GetInstance().get_inputs_number_points_sampled_waveforms();
    prepared.referenceVoltage = Inputs::calculate_sampled_waveform(mas_access::waveform_ref(voltage.value()).value(), frequency, gridPoints, gridPoints).get_data();
    if (prepared.referenceVoltage.size() != gridPoints) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Current sign convention: the reference winding's voltage sampled to " +
                                    std::to_string(prepared.referenceVoltage.size()) + " points instead of " + std::to_string(gridPoints));
    }
    const auto voltageSeries = WaveformProcessor::calculate_waveform_fourier_series(mas_access::waveform_ref(voltage.value()).value(), frequency, numberPoints);
    std::vector<WaveformProcessor::FourierSeries> currentSeries;
    size_t numberHarmonics = voltageSeries.coefficients.size();
    for (const auto& excitation : excitations) {
        currentSeries.push_back(WaveformProcessor::calculate_waveform_fourier_series(
            mas_access::waveform_ref(mas_access::current_ref(excitation).value()).value(), frequency, numberPoints));
        numberHarmonics = std::min(numberHarmonics, currentSeries.back().coefficients.size());
    }
    if (numberHarmonics < 2) {
        return unassessable(Reason::NO_ALTERNATING_VOLTAGE);
    }

    prepared.d.assign(prepared.otherSideWindings.size(), {});
    for (size_t k = 1; k < numberHarmonics; ++k) {
        const double harmonicFrequency = static_cast<double>(k) * frequency;
        const double omega = 2 * std::numbers::pi * harmonicFrequency;
        const auto voltagePhasor = WaveformProcessor::calculate_harmonic_phasor(voltageSeries, frequency, harmonicFrequency);
        prepared.phi.push_back(voltagePhasor / std::complex<double>(0, omega));
        std::complex<double> masReading = 0;
        std::complex<double> primary = 0;
        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
            const auto ampereTurns = turnsRatio(windingIndex) * WaveformProcessor::calculate_harmonic_phasor(currentSeries[windingIndex], frequency, harmonicFrequency);
            masReading += static_cast<double>(prepared.directions[windingIndex]) * ampereTurns;
            if (isolationSidePerWinding[windingIndex] == IsolationSide::PRIMARY) {
                primary += ampereTurns;
            }
            for (size_t j = 0; j < prepared.otherSideWindings.size(); ++j) {
                if (prepared.otherSideWindings[j] == windingIndex) {
                    prepared.d[j].push_back(2.0 * ampereTurns);
                }
            }
        }
        prepared.a0.push_back(masReading);
        prepared.primary.push_back(primary);
    }
    if (!(inner(prepared.phi, prepared.phi) > 0)) {
        return unassessable(Reason::NO_ALTERNATING_VOLTAGE);
    }
    double signDependent = 0;  // sum of the AC parts' rms, d = 2 N i / N_ref
    double signDependentPeak = 0;
    for (size_t j = 0; j < prepared.d.size(); ++j) {
        signDependent += std::sqrt(inner(prepared.d[j], prepared.d[j])) / 2;
        double peak = 0;
        for (auto value : prepared.otherSideAmpereTurns[j]) {
            peak = std::max(peak, std::fabs(value));
        }
        signDependentPeak += peak;
    }
    if (!(signDependent > 0)) {
        return unassessable(Reason::NO_SIGN_DEPENDENT_CURRENT);
    }
    if (signDependent <= Inputs::negligibleCurrentFraction * signDependentPeak) {
        return unassessable(Reason::SIGN_DEPENDENT_RIPPLE_NEGLIGIBLE);
    }
    return prepared;
}

std::vector<double> turns_of(const Coil& coil) {
    std::vector<double> turns;
    for (const auto& winding : coil.get_functional_description()) {
        turns.push_back(static_cast<double>(winding.get_number_turns()));
    }
    return turns;
}

std::vector<IsolationSide> sides_of(const Coil& coil) {
    std::vector<IsolationSide> sides;
    for (const auto& winding : coil.get_functional_description()) {
        sides.push_back(winding.get_isolation_side());
    }
    return sides;
}

// Reads the subset S of the undecided non-primary windings (a bit mask over otherSideWindings) into the dot.
struct Reading {
    uint64_t mask = 0;
    std::vector<std::complex<double>> net;
    double aa = 0;    // <a_S, a_S>
    double aPhi = 0;  // <a_S, phi>
    // r_S^2 = ||a_S||^2 - 2 alpha <a_S, phi> + alpha^2 ||phi||^2 with alpha = 1 / Lm.
    double residual_squared(double alpha, double phiPhi) const { return std::max(0.0, aa - 2 * alpha * aPhi + alpha * alpha * phiPhi); }
    // The part of a_S that is not in the flux's shape (orthogonal to phi over the AC harmonics), squared.
    double residual_outside_the_flux_squared(double phiPhi) const { return std::max(0.0, aa - aPhi * aPhi / phiPhi); }
};

// Readings[0] is the MAS reading.
std::vector<Reading> readings_of(const Prepared& prepared) {
    const size_t numberOther = prepared.otherSideWindings.size();
    std::vector<uint64_t> masks{0};
    if (numberOther <= CurrentSignConvention::maximumWindingsScoredBySubset) {
        for (uint64_t mask = 1; mask < (uint64_t(1) << numberOther); ++mask) {
            masks.push_back(mask);
        }
    }
    else {
        masks.push_back((uint64_t(1) << std::min<size_t>(numberOther, 63)) - 1);
    }
    std::vector<Reading> readings;
    for (auto mask : masks) {
        Reading reading{mask, prepared.a0};
        for (size_t j = 0; j < numberOther; ++j) {
            if (mask & (uint64_t(1) << j)) {
                for (size_t k = 0; k < reading.net.size(); ++k) {
                    reading.net[k] += prepared.d[j][k];
                }
            }
        }
        reading.aa = inner(reading.net, reading.net);
        reading.aPhi = inner(reading.net, prepared.phi);
        readings.push_back(std::move(reading));
    }
    return readings;
}

// Whether the MAS reading stands whatever the magnetizing inductance is: r_{} <= K r_S for every alpha = 1/Lm >= 0 and
// every S. r_{} does not depend on alpha and r_S^2 is a parabola in it, so r_S's minimum over alpha >= 0 decides.
bool mas_reading_stands_for_any_inductance(const std::vector<Reading>& readings, double phiPhi) {
    const double k2 = std::pow(CurrentSignConvention::residualRatioMargin, 2);
    for (size_t index = 1; index < readings.size(); ++index) {
        const double alpha = std::max(0.0, readings[index].aPhi / phiPhi);
        if (readings[0].residual_outside_the_flux_squared(phiPhi) > k2 * readings[index].residual_squared(alpha, phiPhi)) {
            return false;
        }
    }
    return true;
}

// A winding of reading `mask` whose energy comes from the field, not from the primary side while it conducts (in either
// sense): the primary side puts in less than maximumFlybackPrimaryShare of the energy the outputs take then.
bool is_fed_by_the_field(const Prepared& prepared, uint64_t mask, size_t j) {
    double primaryEnergy = 0;  // into the field, v_ref P
    double outputEnergy = 0;   // out of the field, -v_ref A
    for (size_t i = 0; i < prepared.primaryAmpereTurns.size(); ++i) {
        if (!prepared.otherSideConducting[j][i]) {
            continue;
        }
        double ampereTurns = 0;
        for (size_t other = 0; other < prepared.otherSideAmpereTurns.size(); ++other) {
            ampereTurns += (mask & (uint64_t(1) << other) ? 1.0 : -1.0) * prepared.otherSideAmpereTurns[other][i];
        }
        primaryEnergy += prepared.referenceVoltage[i] * prepared.primaryAmpereTurns[i];
        outputEnergy -= prepared.referenceVoltage[i] * ampereTurns;
    }
    return outputEnergy > 0 && primaryEnergy < CurrentSignConvention::maximumFlybackPrimaryShare * outputEnergy;
}

CurrentSignConventionAssessment unassessed(const Prepared& prepared) {
    CurrentSignConventionAssessment assessment;
    assessment.reason = prepared.reason;
    assessment.currentDirectionPerWinding = prepared.directions;
    assessment.flybackOutputWindings = prepared.handOverWindings;
    return assessment;
}

CurrentSignConventionAssessment assess_prepared(const Prepared& prepared, const std::vector<Reading>& readings, double magnetizingInductance) {
    using C = CurrentSignConvention;
    auto assessment = unassessed(prepared);
    if (prepared.reason != CurrentSignConventionUnassessableReason::NONE) {
        return assessment;
    }
    if (prepared.otherSideWindings.empty()) {
        assessment.verdict = CurrentSignConventionVerdict::FOLLOWS_MAS;
        return assessment;
    }
    if (std::isnan(magnetizingInductance) || !(magnetizingInductance > 0)) {
        assessment.reason = CurrentSignConventionUnassessableReason::NO_MAGNETIZING_INDUCTANCE;
        return assessment;
    }
    assessment.magnetizingInductance = magnetizingInductance;

    const double phiPhi = inner(prepared.phi, prepared.phi);
    const double alpha = 1 / magnetizingInductance;
    size_t best = 0;
    double bestOtherResidual = std::numeric_limits<double>::infinity();
    for (size_t index = 0; index < readings.size(); ++index) {
        const double residual = std::sqrt(index == 0 ? readings[index].residual_outside_the_flux_squared(phiPhi) : readings[index].residual_squared(alpha, phiPhi));
        if (index == 0) {
            assessment.residualMasReading = residual;
            assessment.residualBestReading = residual;
            continue;
        }
        bestOtherResidual = std::min(bestOtherResidual, residual);
        if (residual < assessment.residualBestReading) {
            assessment.residualBestReading = residual;
            best = index;
        }
    }
    auto ratio_to = [&](double residual) { return residual > 0 ? assessment.residualMasReading / residual : std::numeric_limits<double>::infinity(); };
    assessment.residualRatioAgainstBestOtherReading = ratio_to(bestOtherResidual);

    // Ideal-transformer currents: some reading cancels, and the voltage asks for a magnetizing current large enough to
    // turn the verdict (header, AMPERE_TURNS_CANCEL_EXACTLY).
    const double primaryRms = std::sqrt(inner(prepared.primary, prepared.primary));
    const double faradayRms = alpha * std::sqrt(phiPhi);
    if (faradayRms >= 2 * primaryRms / (C::residualRatioMargin + 1)) {
        for (const auto& reading : readings) {
            if (std::sqrt(reading.aa) <= Inputs::negligibleCurrentFraction * primaryRms) {
                assessment.reason = CurrentSignConventionUnassessableReason::AMPERE_TURNS_CANCEL_EXACTLY;
                return assessment;
            }
        }
    }

    assessment.verdict = CurrentSignConventionVerdict::FOLLOWS_MAS;
    assessment.signDependentCurrent = 0;
    if (best == 0) {
        return assessment;
    }
    auto difference = readings[best].net;
    for (size_t k = 0; k < difference.size(); ++k) {
        difference[k] -= prepared.a0[k];
    }
    assessment.signDependentCurrent = std::sqrt(inner(difference, difference));
    assessment.residualRatio = ratio_to(assessment.residualBestReading);
    if (!(assessment.residualRatio > C::residualRatioMargin)) {
        return assessment;
    }
    // Another set of windings explains the voltage as well (within the same margin) without a winding of S* whose sign
    // matters (||D_w|| > (1 + K) r_{S*}: S* without it would not), by reading one outside S* into the dot instead: the
    // operating point leaves open which of them is written the other way round, and none can be named.
    const double explained = C::residualRatioMargin * assessment.residualBestReading;
    const uint64_t bestMask = readings[best].mask;
    uint64_t decisiveMask = 0;
    for (size_t j = 0; j < prepared.otherSideWindings.size(); ++j) {
        if ((bestMask & (uint64_t(1) << j)) && std::sqrt(inner(prepared.d[j], prepared.d[j])) > explained + assessment.residualBestReading) {
            decisiveMask |= uint64_t(1) << j;
        }
    }
    for (size_t index = 1; index < readings.size(); ++index) {
        const uint64_t mask = readings[index].mask;
        if ((mask & ~bestMask) != 0 && (decisiveMask & ~mask) != 0 && std::sqrt(readings[index].residual_squared(alpha, phiPhi)) <= explained) {
            assessment.verdict = CurrentSignConventionVerdict::NOT_ASSESSABLE;
            assessment.reason = CurrentSignConventionUnassessableReason::AMBIGUOUS_WINDINGS;
            return assessment;
        }
    }
    for (size_t j = 0; j < prepared.otherSideWindings.size(); ++j) {
        if (!(readings[best].mask & (uint64_t(1) << j))) {
            continue;
        }
        const size_t windingIndex = prepared.otherSideWindings[j];
        if (is_fed_by_the_field(prepared, readings[best].mask, j)) {
            assessment.flybackOutputWindings.push_back(windingIndex);
            assessment.currentDirectionPerWinding[windingIndex] = 1;
        }
        else {
            assessment.windingsReadIntoDot.push_back(windingIndex);
            assessment.verdict = CurrentSignConventionVerdict::VIOLATES_MAS;
        }
    }
    return assessment;
}

CurrentSignConventionException build_exception(const CurrentSignConventionAssessment& assessment, const std::vector<std::string>& windingNames,
                                               const OperatingPoint& operatingPoint, std::optional<size_t> operatingPointIndex) {
    CurrentSignConventionException::Details details;
    details.windingIndices = assessment.windingsReadIntoDot;
    for (auto windingIndex : assessment.windingsReadIntoDot) {
        details.windingNames.push_back(windingIndex < windingNames.size() ? windingNames[windingIndex] : std::string());
    }
    details.operatingPointIndex = operatingPointIndex;
    details.operatingPointName = operatingPoint.get_name();
    details.magnetizingInductance = assessment.magnetizingInductance;
    details.residualMasReading = assessment.residualMasReading;
    details.residualIntoDotReading = assessment.residualBestReading;
    details.residualRatio = assessment.residualRatio;
    return CurrentSignConventionException(std::move(details));
}

std::vector<std::string> names_of(const Coil& coil) {
    std::vector<std::string> names;
    for (const auto& winding : coil.get_functional_description()) {
        names.push_back(winding.get_name());
    }
    return names;
}

} // namespace

CurrentSignConventionAssessment CurrentSignConvention::assess(const OperatingPoint& operatingPoint, const Coil& coil, double magnetizingInductance) {
    const auto prepared = prepare(operatingPoint, turns_of(coil), sides_of(coil));
    if (prepared.reason != CurrentSignConventionUnassessableReason::NONE) {
        return unassessed(prepared);
    }
    return assess_prepared(prepared, readings_of(prepared), magnetizingInductance);
}

std::vector<int8_t> CurrentSignConvention::resolve_current_directions(const OperatingPoint& operatingPoint, const Magnetic& magnetic,
                                                                      std::optional<size_t> operatingPointIndex) {
    const auto& coil = magnetic.get_coil();
    const auto prepared = prepare(operatingPoint, turns_of(coil), sides_of(coil));
    if (prepared.reason != CurrentSignConventionUnassessableReason::NONE || prepared.otherSideWindings.empty()) {
        return prepared.directions;
    }
    const auto readings = readings_of(prepared);
    if (mas_reading_stands_for_any_inductance(readings, inner(prepared.phi, prepared.phi))) {
        return prepared.directions;
    }
    const double magnetizingInductance = resolve_dimensional_values(
        MagnetizingInductance().calculate_inductance_from_number_turns_and_gapping(magnetic.get_core(), coil).get_magnetizing_inductance());
    const auto assessment = assess_prepared(prepared, readings, magnetizingInductance);
    if (assessment.verdict == CurrentSignConventionVerdict::VIOLATES_MAS) {
        throw build_exception(assessment, names_of(coil), operatingPoint, operatingPointIndex);
    }
    return assessment.currentDirectionPerWinding;
}

void CurrentSignConvention::check(const OperatingPoint& operatingPoint, const Magnetic& magnetic, std::optional<size_t> operatingPointIndex) {
    resolve_current_directions(operatingPoint, magnetic, operatingPointIndex);
}

void CurrentSignConvention::check_adviser_inputs(const Inputs& inputs, const std::optional<Coil>& coil) {
    const auto& designRequirements = inputs.get_design_requirements();
    const auto& operatingPoints = inputs.get_operating_points();
    for (size_t operatingPointIndex = 0; operatingPointIndex < operatingPoints.size(); ++operatingPointIndex) {
        const auto& operatingPoint = operatingPoints[operatingPointIndex];
        const size_t numberWindings = operatingPoint.get_excitations_per_winding().size();
        std::vector<double> turns;
        std::vector<IsolationSide> sides;
        std::vector<std::string> names;
        if (coil && coil->get_functional_description().size() == numberWindings) {
            turns = turns_of(coil.value());
            sides = sides_of(coil.value());
            names = names_of(coil.value());
        }
        else {
            const auto& turnsRatios = designRequirements.get_turns_ratios();
            if (turnsRatios.size() + 1 != numberWindings) {
                continue;  // the adviser's own checks name this
            }
            turns.push_back(1);
            for (const auto& turnsRatio : turnsRatios) {
                turns.push_back(1 / resolve_dimensional_values(turnsRatio));
            }
            sides = Inputs::resolve_winding_isolation_sides(designRequirements.get_isolation_sides(), numberWindings);
            sides.resize(numberWindings);
        }
        const auto prepared = prepare(operatingPoint, turns, sides);
        if (prepared.reason != CurrentSignConventionUnassessableReason::NONE || prepared.otherSideWindings.empty()) {
            continue;
        }
        const auto readings = readings_of(prepared);
        if (mas_reading_stands_for_any_inductance(readings, inner(prepared.phi, prepared.phi))) {
            continue;
        }
        const auto requirement = designRequirements.get_magnetizing_inductance();
        const double lowest = resolve_dimensional_values(requirement, DimensionalValues::MINIMUM);
        const double highest = requirement.get_maximum() || requirement.get_nominal() ? resolve_dimensional_values(requirement, DimensionalValues::MAXIMUM)
                                                                                      : std::numeric_limits<double>::infinity();
        const auto assessment = assess_prepared(prepared, readings, lowest);
        if (assessment.verdict != CurrentSignConventionVerdict::VIOLATES_MAS ||
            assess_prepared(prepared, readings, highest).windingsReadIntoDot != assessment.windingsReadIntoDot) {
            continue;
        }
        throw build_exception(assessment, names, operatingPoint, operatingPointIndex);
    }
}

json current_sign_convention_error_to_json(const CurrentSignConventionException& exception) {
    json error;
    error["code"] = to_string(exception.code());
    error["message"] = exception.message();
    error["operatingPointIndex"] = exception.operating_point_index() ? json(exception.operating_point_index().value()) : json(nullptr);
    error["windingIndices"] = exception.winding_indices();
    return error;
}

} // namespace OpenMagnetics
