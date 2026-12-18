/** @file src/circuit.cpp
 *  @brief Circuit simulation
 *  @author hdkghc
 *  @version 0.1
 *  Copyright (C) 2026 hdkghc (peitongxin@outlook.com)

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */
#include "cao2/circuit/circuit.hpp"

#include <algorithm>
#include <cmath>

namespace cao2 {
namespace circuit {

const char* version() { return "circuit-0.1-skeleton"; }

double parallelResistance(const std::vector<double>& ohms) {
    double inv = 0;
    for (double r : ohms) { if (r <= 0) return 0; inv += 1 / r; }
    return inv ? 1 / inv : 0;
}
double voltageDivider(double vin, double r1, double r2) {
    return (r1 + r2 == 0) ? 0 : vin * r2 / (r1 + r2);
}
double rcStep(double v, double r, double c, double t) {
    if (r <= 0 || c <= 0) return 0;
    return v * (1 - std::exp(-t / (r * c)));
}
double impedance(double r, double f, double c, double l) {
    double xc = (c > 0 && f > 0) ? 1 / (2 * M_PI * f * c) : 0;
    double xl = (f > 0) ? 2 * M_PI * f * l : 0;
    return std::sqrt(r * r + (xl - xc) * (xl - xc));
}
} // namespace circuit
} // namespace cao2
