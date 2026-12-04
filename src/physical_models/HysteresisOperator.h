#pragma once
// Rate-independent hysteresis operator for a soft magnetic material (ABT #2814).
//
// A field history H(t) in, the flux density B(t) out, with remanence, coercivity, minor loops and
// saturation: a Preisach operator with a factorised Lorentzian density (centred at +-Hp, spread a) for the
// irreversible magnetisation, plus a reversible arctangent curve. Wiping-out and congruent (closed) minor
// loops hold by construction. It is identified from the four numbers a datasheet gives at one temperature:
// the saturation flux density Bsat at its field Hsat (the loop tip), the remanence Br, the coercive force Hc,
// and the initial permeability mu_i.
//
// From the demagnetised state it starts with the reversible slope only (the irreversible part grows as H^2:
// Rayleigh), so the initial permeability is the reversible one and a small-signal drive reproduces the linear
// permeability: a caller that adds frequency dispersion to the linear part does not count the small-signal
// loss twice.
//
// Chosen over Jiles-Atherton (Alf, 2026-12-03: "implement all of them and evaluate all of them, get the best").
// Both were identified from the same four numbers and run against the 53 measured MAS loops (bhCycle):
//   Preisach (a = 0.75 Hp): 52 of 53 identified; branch error rms median 6.8 % of Bsat, secant mu_a error median
//     18 %; minor loops closed; 55 ns per step; identification 2 ms.
//   Jiles-Atherton (best c = 0.4): 34 of 53 identified (the rest cannot reach Bsat, Br and Hc together: the loop
//     folds over), 6.2 % / 15 % on those; a biased minor loop ratchets for its first ~5 cycles before it closes
//     (N87: by 40 % of its height);
//     330 ns per step; identification 60 ms.
// The comparison code is kept with the bored-core simulator's report (hysteresis_evaluation).
//
// Header-only and free of MKF types: MKF builds the loop data from a CoreMaterial
// (AmplitudePermeability::get_hysteresis_loop_data), and OMFEM's time-domain engine includes this file to run
// one operator per core element. Units: H in A/m, B in T, M in A/m. Nothing here substitutes a value: data
// that cannot produce an operator throws std::invalid_argument with the reason.
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace OpenMagnetics::Hysteresis {

constexpr double kVacuumPermeability = 1.25663706212e-6;

// The datasheet numbers the operator is identified from, at one temperature.
struct LoopData {
    double saturationFluxDensity;   // Bsat (T), the loop tip
    double saturationFieldStrength; // Hsat (A/m), the field Bsat is given at
    double remanence;               // Br (T)
    double coerciveForce;           // Hc (A/m)
    double initialPermeability;     // mu_i (relative)
};

// The Lorentzian spread relative to the switching-field centre, a / Hp: the shape the 53 measured MAS loops
// favour (branch error rms median 10.1 / 9.1 / 7.0 / 6.8 / 7.2 / 7.4 % of Bsat at 0.1 / 0.2 / 0.5 / 0.75 / 1.5 / 2).
constexpr double kPreisachShape = 0.75;

inline void check_loop_data(const LoopData& d) {
    auto positive = [](double v) { return std::isfinite(v) && v > 0; };
    if (!positive(d.saturationFluxDensity) || !positive(d.saturationFieldStrength) || !positive(d.remanence) ||
        !positive(d.coerciveForce) || !(std::isfinite(d.initialPermeability) && d.initialPermeability > 1)) {
        throw std::invalid_argument("hysteresis operator: Bsat, Hsat, Br, Hc must be positive and mu_i above 1");
    }
    if (!(d.remanence < d.saturationFluxDensity - kVacuumPermeability * d.saturationFieldStrength)) {
        throw std::invalid_argument("hysteresis operator: remanence " + std::to_string(d.remanence) +
                                    " T is not below the saturation magnetisation (Bsat - mu0 Hsat)");
    }
    if (!(d.coerciveForce < d.saturationFieldStrength)) {
        throw std::invalid_argument("hysteresis operator: coercive force is not below the saturation field strength");
    }
}

// ---------------------------------------------------------------------------------------------------------
// Preisach operator with a factorised Lorentzian density
//   P(alpha, beta) = 1 / [(1 + ((alpha - Hp)/a)^2) (1 + ((beta + Hp)/a)^2)],  -Hmax <= beta <= alpha <= Hmax
// Its Everett function E(alpha, beta) (the density integrated over the triangle beta <= beta' <= alpha' <= alpha)
// reduces to one cumulative integral Q(x) = int_{-Hmax}^x f(t) G(t) dt:
//   E(alpha, beta) = Q(alpha) - Q(beta) - G(beta) (F(alpha) - F(beta)),
//   f(t) = 1/(1 + ((t - Hp)/a)^2),  F(t) = a atan((t - Hp)/a),  G(t) = a atan((t + Hp)/a).
// The irreversible magnetisation is Mi * y, y in [-1, 1] the normalised Preisach output.
// ---------------------------------------------------------------------------------------------------------
class LorentzianPreisach {
  public:
    struct Parameters {
        double centre;                     // Hp (A/m): the switching fields' centre
        double spread;                     // a (A/m): the Lorentzian half width
        double irreversibleMagnetisation;  // Mi (A/m)
        double reversibleMagnetisation;    // Mr (A/m): M_rev = Mr (2/pi) atan(H / hr)
        double reversibleField;            // hr (A/m)
        double maximumField;               // Hmax (A/m): the Preisach plane's edge; above it the irreversible part is saturated
    };

    // The Everett function, built once per parameter set and shared by every operator state that uses it.
    class Everett {
      public:
        explicit Everett(const Parameters& p, int samples = 4001) : _p(p) {
            if (!(p.centre > 0 && p.spread > 0 && p.maximumField > p.centre && p.irreversibleMagnetisation > 0 &&
                  p.reversibleMagnetisation > 0 && p.reversibleField > 0)) {
                throw std::invalid_argument("Preisach operator: parameters out of range");
            }
            _n = samples;
            _dx = 2 * p.maximumField / (samples - 1);
            _q.assign(samples, 0.0);
            // each cell by 3-point Gauss-Legendre (error ~ dx^6), so the samples match the Hermite derivative
            const double g3 = std::sqrt(0.6);
            for (int i = 1; i < samples; i++) {
                double centre = -p.maximumField + (i - 0.5) * _dx, h = 0.5 * _dx;
                auto fg = [&](double x) { return f(x) * G(x); };
                _q[i] = _q[i - 1] + h * (5.0 / 9 * fg(centre - g3 * h) + 8.0 / 9 * fg(centre) + 5.0 / 9 * fg(centre + g3 * h));
            }
            _total = value(p.maximumField, -p.maximumField);
        }
        double value(double alpha, double beta) const {
            if (!(alpha > beta)) return 0.0;
            if (alpha - beta < 8 * _dx) {
                // short interval: E = int_beta^alpha f(x) (G(x) - G(beta)) dx by 8-point Gauss-Legendre, exact to
                // second order at the diagonal (where the slope of E is zero: the Rayleigh start)
                static const double xg[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
                static const double wg[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
                const double mid = 0.5 * (alpha + beta), half = 0.5 * (alpha - beta), gBeta = G(beta);
                double sum = 0.0;
                for (int i = 0; i < 4; i++) {
                    for (double sign : {-1.0, 1.0}) {
                        double x = mid + sign * half * xg[i];
                        sum += wg[i] * f(x) * (G(x) - gBeta);
                    }
                }
                return sum * half;
            }
            return Q(alpha) - Q(beta) - G(beta) * (F(alpha) - F(beta));
        }
        // its partial derivatives: dE/dalpha = f(alpha) (G(alpha) - G(beta)), dE/dbeta = -g(beta) (F(alpha) - F(beta))
        double d_alpha(double alpha, double beta) const { return alpha > beta ? f(alpha) * (G(alpha) - G(beta)) : 0.0; }
        double d_beta(double alpha, double beta) const {
            if (!(alpha > beta)) return 0.0;
            double u = (beta + _p.centre) / _p.spread;
            return -(1.0 / (1.0 + u * u)) * (F(alpha) - F(beta));
        }
        double total() const { return _total; }
        const Parameters& parameters() const { return _p; }

      private:
        double f(double t) const { double u = (t - _p.centre) / _p.spread; return 1.0 / (1.0 + u * u); }
        double F(double t) const { return _p.spread * std::atan((t - _p.centre) / _p.spread); }
        double G(double t) const { return _p.spread * std::atan((t + _p.centre) / _p.spread); }
        // Q between its samples: cubic Hermite with the exact derivative Q' = f G
        double Q(double x) const {
            double s = (x + _p.maximumField) / _dx;
            if (s <= 0) return 0.0;
            if (s >= _n - 1) return _q.back();
            int i = int(s);
            double t = s - i;
            double x0 = -_p.maximumField + i * _dx, x1 = x0 + _dx;
            double d0 = f(x0) * G(x0) * _dx, d1 = f(x1) * G(x1) * _dx;
            double t2 = t * t, t3 = t2 * t;
            return (2 * t3 - 3 * t2 + 1) * _q[i] + (t3 - 2 * t2 + t) * d0 + (-2 * t3 + 3 * t2) * _q[i + 1] + (t3 - t2) * d1;
        }
        Parameters _p;
        int _n;
        double _dx;
        std::vector<double> _q;
        double _total;
    };

    explicit LorentzianPreisach(std::shared_ptr<const Everett> everett) : _e(std::move(everett)) { set_demagnetised(); }

    const Parameters& parameters() const { return _e->parameters(); }

    // States. Demagnetised: the staircase left by an alternating field decaying from Hmax to 0 (the output is 0
    // within the staircase's resolution, 1e-3 of Mi). Remanent: down from +Hmax (sign > 0) or up
    // from -Hmax (sign < 0) to H = 0.
    void set_demagnetised() {
        const auto& p = parameters();
        _r.assign(1, -p.maximumField);
        // an alternating field decaying from Hmax: 4 % per reversal plus a / 32, so the staircase is fine where the
        // density is (around +-Hp, width a), then halving below a / 32 down to 1e-9 Hmax: the last reversals sit at
        // the origin, so a small signal from here sees the reversible slope only
        double amplitude = p.maximumField;
        while (amplitude > 1e-9 * p.maximumField) {
            amplitude = amplitude > p.spread / 32 ? amplitude - (0.04 * amplitude + p.spread / 32) : 0.5 * amplitude;
            if (amplitude <= 0) break;
            _r.push_back(_r.size() % 2 == 1 ? amplitude : -amplitude);
        }
        _current = 0.0;
        rebuild_prefix();
    }
    void set_remanent(int sign) {
        double hmax = parameters().maximumField;
        _r.assign(1, -hmax);
        if (sign > 0) _r.push_back(hmax);
        _current = 0.0;
        rebuild_prefix();
    }

    double field() const { return _current; }

    // B at field H if H were applied now, without changing the state.
    double flux_density_at(double H) const {
        return kVacuumPermeability * (H + reversible(H) + parameters().irreversibleMagnetisation * output(H));
    }
    // Apply H (the next value of the history) and return B.
    double apply(double H) {
        double h = clip(H);
        Plan plan = make_plan(h);
        double y = output_of(plan, h);
        commit(plan, h);
        return kVacuumPermeability * (H + reversible(H) + parameters().irreversibleMagnetisation * y);
    }
    double irreversible_magnetisation() const { return parameters().irreversibleMagnetisation * output(_current); }
    // dB/dH / mu0 (the relative differential permeability) at field H on the branch that leads there from the current
    // state (rising if H is above the current field, falling if below; at the current field itself, rising), without
    // changing the state. Analytic, from the Everett function's partial derivatives.
    double differential_permeability_at(double H) const {
        const auto& p = parameters();
        double reversible = p.reversibleMagnetisation * (2.0 / M_PI) * p.reversibleField / (p.reversibleField * p.reversibleField + H * H);
        double hmax = p.maximumField;
        if (H >= hmax || H <= -hmax) return 1.0 + reversible;
        double h = H;
        size_t n = _r.size();
        Plan plan = (h == _current) ? make_plan(std::nextafter(h, std::numeric_limits<double>::infinity())) : make_plan(h);
        size_t m = plan.keep;
        auto v = [&](size_t i) { return i < n ? _r[i] : _current; };
        double dy = (m % 2 == 1) ? 2 * _e->d_alpha(h, v(m - 1)) : -2 * _e->d_beta(v(m - 1), h);
        return 1.0 + reversible + p.irreversibleMagnetisation * dy / _e->total();
    }

  private:
    struct Plan { size_t keep; bool pushCurrent; };

    double clip(double H) const { double m = parameters().maximumField; return std::clamp(H, -m, m); }
    double reversible(double H) const {
        const auto& p = parameters();
        return p.reversibleMagnetisation * (2.0 / M_PI) * std::atan(H / p.reversibleField);
    }
    double output(double H) const { double h = clip(H); return output_of(make_plan(h), h); }

    // The reversal sequence after h: the committed reversals r, the current field as a new reversal when the
    // direction turns, and the wiping-out of every reversal pair that h passes.
    Plan make_plan(double h) const {
        size_t n = _r.size();
        if (h == _current) return {n, false};
        bool lastIsMinimum = (n % 2 == 1);  // r[0] = -Hmax is a minimum; reversals alternate
        bool increasing = h > _current;
        bool push = increasing != lastIsMinimum;
        size_t m = n + (push ? 1 : 0);
        auto v = [&](size_t i) { return i < n ? _r[i] : _current; };
        while (m >= 3) {
            double previous = v(m - 2);  // the last reversal of the kind h is moving towards
            if (increasing ? h >= previous : h <= previous) m -= 2;
            else break;
        }
        return {m, push};
    }
    // y for the sequence v[0..m) followed by h. With the prefix sums P[i] (i even) of the complete reversal pairs:
    //   h a maximum (v[m-1] a minimum, m odd):  y = P(m-1) + 2 E(h, v[m-1])
    //   h a minimum (v[m-1] a maximum, m even): y = P(m-2) + 2 [E(v[m-1], v[m-2]) - E(v[m-1], h)]
    double output_of(const Plan& plan, double h) const {
        size_t n = _r.size(), m = plan.keep;
        auto v = [&](size_t i) { return i < n ? _r[i] : _current; };
        auto prefix = [&](size_t i) {  // i even, i <= m - 1
            if (i < n) return _p[i];
            // i == n: the current field pushed as a minimum at index n (n even)
            return _p[n - 2] + 2 * (_e->value(_r[n - 1], _r[n - 2]) - _e->value(_r[n - 1], _current));
        };
        double y;
        if (m % 2 == 1) {
            y = prefix(m - 1) + 2 * _e->value(h, v(m - 1));
        } else {
            y = prefix(m - 2) + 2 * (_e->value(v(m - 1), v(m - 2)) - _e->value(v(m - 1), h));
        }
        return y / _e->total();
    }
    void commit(const Plan& plan, double h) {
        size_t n = _r.size();
        if (plan.keep <= n) {
            _r.resize(plan.keep);
            _p.resize(plan.keep);
        } else {
            _r.push_back(_current);
            _p.push_back(0.0);
            if (_r.size() % 2 == 1) {  // a minimum at an even index: its prefix sum completes the pair before it
                size_t i = _r.size() - 1;
                _p[i] = _p[i - 2] + 2 * (_e->value(_r[i - 1], _r[i - 2]) - _e->value(_r[i - 1], _r[i]));
            }
        }
        _current = h;
    }
    void rebuild_prefix() {
        _p.assign(_r.size(), 0.0);
        _p[0] = -_e->total();
        for (size_t i = 2; i < _r.size(); i += 2) {
            _p[i] = _p[i - 2] + 2 * (_e->value(_r[i - 1], _r[i - 2]) - _e->value(_r[i - 1], _r[i]));
        }
    }

    std::shared_ptr<const Everett> _e;
    std::vector<double> _r;  // reversal points, alternating minimum (even index) / maximum (odd index), _r[0] = -Hmax
    std::vector<double> _p;  // prefix sums at even indices (unnormalised Everett units)
    double _current;
};

// ---------------------------------------------------------------------------------------------------------
// Major-loop measurements of an operator: Br, Hc and B at the tip, after cycling to a steady loop.
// ---------------------------------------------------------------------------------------------------------
struct MajorLoop {
    double tipFluxDensity, remanence, coerciveForce;
};

template <typename Operator>
MajorLoop measure_major_loop(Operator op, double tipField, int samplesPerBranch = 400) {
    // two full cycles from the current state, then the falling branch is read
    for (int cycle = 0; cycle < 2; cycle++) {
        for (int i = 1; i <= samplesPerBranch; i++) op.apply(tipField * (double(i) / samplesPerBranch));
        for (int i = 1; i <= 2 * samplesPerBranch; i++) op.apply(tipField * (1.0 - 2.0 * i / (2 * samplesPerBranch)));
    }
    MajorLoop loop{};
    loop.tipFluxDensity = 0;
    for (int i = 1; i <= samplesPerBranch; i++) loop.tipFluxDensity = op.apply(tipField * (-1.0 + 2.0 * i / samplesPerBranch));
    // falling branch: B(0) and the zero crossing
    double previousH = tipField, previousB = loop.tipFluxDensity;
    bool remanenceFound = false, coerciveFound = false;
    for (int i = 1; i <= 4 * samplesPerBranch; i++) {
        double H = tipField * (1.0 - 2.0 * i / (4 * samplesPerBranch));
        double B = op.apply(H);
        if (!remanenceFound && H <= 0) {
            loop.remanence = previousB + (B - previousB) * (0 - previousH) / (H - previousH);
            remanenceFound = true;
        }
        if (!coerciveFound && B <= 0) {
            loop.coerciveForce = -(previousH + (H - previousH) * (0 - previousB) / (B - previousB));
            coerciveFound = true;
        }
        previousH = H;
        previousB = B;
    }
    if (!remanenceFound || !coerciveFound) {
        throw std::invalid_argument("hysteresis operator: the major loop does not cross B = 0 within the tip field");
    }
    return loop;
}

// ---------------------------------------------------------------------------------------------------------
// Identification from the datasheet numbers.
// ---------------------------------------------------------------------------------------------------------

// Preisach: Hmax = Hsat (the irreversible part is saturated at the loop tip), a = shape * Hp, and
//   Br  = mu0 Mi y_rem(Hp)                                       (M_rev(0) = 0)
//   Bsat = mu0 (Hsat + Mr (2/pi) atan(Hsat / hr) + Mi)            (y = 1 at Hmax)
//   mu_i - 1 = 2 Mr / (pi hr)                                    (initial slope: reversible only)
//   B(-Hc) = 0 on the falling branch                             -> Hp (bisection)
inline LorentzianPreisach::Parameters identify_preisach(const LoopData& d, double shape) {
    check_loop_data(d);
    if (!(shape > 0)) throw std::invalid_argument("Preisach identification: the shape (a / Hp) must be positive");
    const double mu0 = kVacuumPermeability, chi = d.initialPermeability - 1, hmax = d.saturationFieldStrength;
    auto build = [&](double hp, double* residual) {
        LorentzianPreisach::Parameters p{hp, shape * hp, 1.0, 1.0, 1.0, hmax};
        LorentzianPreisach::Everett e(p);
        double yRemanent = 1 - 2 * e.value(hmax, 0) / e.total();
        if (!(yRemanent > 0)) throw std::invalid_argument("Preisach identification: no remanence for this centre");
        p.irreversibleMagnetisation = d.remanence / mu0 / yRemanent;
        double rest = d.saturationFluxDensity / mu0 - hmax - p.irreversibleMagnetisation;
        if (!(rest > 0 && rest < chi * hmax)) {
            throw std::invalid_argument("Preisach identification: Bsat, Br and mu_i leave no reversible magnetisation (" +
                                        std::to_string(rest) + " A/m)");
        }
        double lo = rest * 1e-6, hi = rest * 1e6;  // Mr: Mr (2/pi) atan(Hsat pi chi / (2 Mr)) = rest, increasing in Mr
        for (int i = 0; i < 200; i++) {
            double mr = std::sqrt(lo * hi);
            double value = mr * (2 / M_PI) * std::atan(hmax * M_PI * chi / (2 * mr));
            (value < rest ? lo : hi) = mr;
        }
        p.reversibleMagnetisation = std::sqrt(lo * hi);
        p.reversibleField = 2 * p.reversibleMagnetisation / (M_PI * chi);
        double yAtMinusHc = 1 - 2 * e.value(hmax, -d.coerciveForce) / e.total();
        *residual = -d.coerciveForce + p.reversibleMagnetisation * (2 / M_PI) * std::atan(-d.coerciveForce / p.reversibleField) +
                    p.irreversibleMagnetisation * yAtMinusHc;
        return p;
    };
    // the residual rises with Hp (the irreversible part switches later); bracket and bisect in log Hp
    double lo = d.coerciveForce * 1e-3, hi = hmax / (1 + 4 * shape);
    double rLo, rHi;
    try { build(lo, &rLo); } catch (const std::invalid_argument&) { rLo = -std::numeric_limits<double>::infinity(); }
    build(hi, &rHi);
    if (!(rLo < 0 && rHi > 0)) {
        throw std::invalid_argument("Preisach identification: no switching-field centre reproduces Hc = " + std::to_string(d.coerciveForce) +
                                    " A/m (residual " + std::to_string(rLo) + " .. " + std::to_string(rHi) + ")");
    }
    for (int i = 0; i < 100; i++) {
        double mid = std::sqrt(lo * hi), r;
        bool ok = true;
        try { build(mid, &r); } catch (const std::invalid_argument&) { ok = false; r = -1; }
        ((ok && r > 0) ? hi : lo) = mid;
        if (hi / lo - 1 < 1e-10) break;
    }
    double r;
    return build(hi, &r);
}

}  // namespace OpenMagnetics::Hysteresis
