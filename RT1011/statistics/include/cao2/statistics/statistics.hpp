/** @file include/cao2/statistics/statistics.hpp
 *  @brief Descriptive statistics and regression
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
#ifndef CAO2_STATISTICS_HPP_
#define CAO2_STATISTICS_HPP_

#include <cstddef>
#include <vector>

namespace cao2 {
namespace statistics {

const char* version();

struct Summary {
    double mean = 0, variance = 0, stddev = 0, median = 0, min = 0, max = 0;
};
Summary summarize(const std::vector<double>& xs);
double covariance(const std::vector<double>& xs, const std::vector<double>& ys);
double correlation(const std::vector<double>& xs, const std::vector<double>& ys);
struct LinearFit { double slope = 0, intercept = 0, r2 = 0; };
LinearFit linearRegression(const std::vector<double>& xs, const std::vector<double>& ys);
std::vector<double> histogram(const std::vector<double>& xs, size_t bins);
} // namespace statistics
} // namespace cao2
#endif
