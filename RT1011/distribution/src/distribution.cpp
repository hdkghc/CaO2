/** @file src/distribution.cpp
 *  @brief Probability distributions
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
#include "cao2/distribution/distribution.hpp"

#include <algorithm>
#include <cmath>

namespace cao2 {
namespace distribution {

const char* version() { return "distribution-0.1-skeleton"; }

double normalPdf(double x, double mu, double sigma) {
    if (sigma <= 0) return 0;
    double z = (x - mu) / sigma;
    return std::exp(-0.5 * z * z) / (sigma * std::sqrt(2 * M_PI));
}
double normalCdf(double x, double mu, double sigma) {
    if (sigma <= 0) return 0;
    return 0.5 * (1 + std::erf((x - mu) / (sigma * std::sqrt(2))));
}
double binomialPmf(int k, int n, double p) {
    if (k < 0 || k > n || p < 0 || p > 1) return 0;
    double c = 1;
    for (int i = 1; i <= k; ++i) c = c * (n - k + i) / i;
    return c * std::pow(p, k) * std::pow(1 - p, n - k);
}
double poissonPmf(int k, double lambda) {
    if (k < 0 || lambda < 0) return 0;
    double f = 1; for (int i = 1; i <= k; ++i) f *= i;
    return std::exp(-lambda) * std::pow(lambda, k) / f;
}
double exponentialPdf(double x, double lambda) {
    return (x < 0 || lambda <= 0) ? 0 : lambda * std::exp(-lambda * x);
}
double uniformPdf(double x, double a, double b) {
    return (b <= a) ? 0 : ((x >= a && x <= b) ? 1 / (b - a) : 0);
}
} // namespace distribution
} // namespace cao2
