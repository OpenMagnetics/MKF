#pragma once
#include <spline.h>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace OpenMagnetics {

// ABT #1612: every curve MKF fits through tabulated points is built here. tk::spline needs three points; it only asserts
// it, so a release build given two read past its coefficients and returned 6.19 halfway between 5 and 7.
// Three points or more: the spline as asked for. Two: the straight line through them (their midpoint is added, which
// makes the library's curve that line). One: its value everywhere; callers clamp to the tabulated range. None: throws.
inline tk::spline fit_spline(std::vector<double> x, std::vector<double> y, tk::spline::spline_type type, bool makeMonotonic = false) {
    if (x.size() != y.size() || x.empty()) {
        throw std::invalid_argument("A curve cannot be fitted through " + std::to_string(x.size()) + " abscissas and " +
                                    std::to_string(y.size()) + " values");
    }
    if (x.size() == 1) {
        const double centre = x[0], value = y[0];
        const double step = centre != 0 ? 0.5 * (centre > 0 ? centre : -centre) : 1.0;
        x = {centre - step, centre, centre + step};
        y = {value, value, value};
    } else if (x.size() == 2) {
        x.insert(x.begin() + 1, 0.5 * (x[0] + x[1]));
        y.insert(y.begin() + 1, 0.5 * (y[0] + y[1]));
    }
    return tk::spline(x, y, type, makeMonotonic);
}

} // namespace OpenMagnetics
