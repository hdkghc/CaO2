/** @file include/cao2/distribution/distribution.hpp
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
#ifndef CAO2_DISTRIBUTION_HPP_
#define CAO2_DISTRIBUTION_HPP_

#include <cstddef>
#include <vector>

namespace cao2 {
namespace distribution {

const char* version();

double normalPdf(double x, double mu = 0, double sigma = 1);
double normalCdf(double x, double mu = 0, double sigma = 1);
double binomialPmf(int k, int n, double p);
double poissonPmf(int k, double lambda);
double exponentialPdf(double x, double lambda = 1);
double uniformPdf(double x, double a = 0, double b = 1);
} // namespace distribution
} // namespace cao2
#endif
