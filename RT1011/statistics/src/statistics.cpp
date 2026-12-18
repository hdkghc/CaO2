/** @file src/statistics.cpp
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
#include "cao2/statistics/statistics.hpp"

#include <algorithm>
#include <cmath>

namespace cao2 {
namespace statistics {

const char* version() { return "statistics-0.1-skeleton"; }

Summary summarize(const std::vector<double>& xs) {
    Summary s;
    if (xs.empty()) return s;
    double sum = 0; s.min = s.max = xs.front();
    for (double v : xs) { sum += v; s.min = std::min(s.min, v); s.max = std::max(s.max, v); }
    s.mean = sum / xs.size();
    double sq = 0;
    for (double v : xs) sq += (v - s.mean) * (v - s.mean);
    s.variance = sq / xs.size(); s.stddev = std::sqrt(s.variance);
    std::vector<double> t = xs; std::sort(t.begin(), t.end());
    size_t n = t.size();
    s.median = (n % 2) ? t[n / 2] : (t[n / 2 - 1] + t[n / 2]) / 2;
    return s;
}
double covariance(const std::vector<double>& xs, const std::vector<double>& ys) {
    size_t n = std::min(xs.size(), ys.size()); if (!n) return 0;
    Summary sx = summarize(xs), sy = summarize(ys);
    double acc = 0;
    for (size_t i = 0; i < n; ++i) acc += (xs[i] - sx.mean) * (ys[i] - sy.mean);
    return acc / n;
}
double correlation(const std::vector<double>& xs, const std::vector<double>& ys) {
    double c = covariance(xs, ys), sx = summarize(xs).stddev, sy = summarize(ys).stddev;
    return (sx * sy == 0) ? 0 : c / (sx * sy);
}
LinearFit linearRegression(const std::vector<double>& xs, const std::vector<double>& ys) {
    LinearFit f;
    double cov = covariance(xs, ys), vx = summarize(xs).variance;
    if (vx == 0) return f;
    f.slope = cov / vx;
    f.intercept = summarize(ys).mean - f.slope * summarize(xs).mean;
    double ss = 0, st = 0, my = summarize(ys).mean;
    for (size_t i = 0; i < std::min(xs.size(), ys.size()); ++i) {
        double d = ys[i] - (f.slope * xs[i] + f.intercept);
        ss += d * d; st += (ys[i] - my) * (ys[i] - my);
    }
    f.r2 = (st == 0) ? 1 : 1 - ss / st;
    return f;
}
std::vector<double> histogram(const std::vector<double>& xs, size_t bins) {
    std::vector<double> h(bins, 0);
    if (xs.empty() || !bins) return h;
    Summary s = summarize(xs); double span = s.max - s.min;
    for (double v : xs) {
        size_t k = (span == 0) ? 0 : (size_t)((v - s.min) / span * bins);
        if (k >= bins) k = bins - 1;
        ++h[k];
    }
    return h;
}
} // namespace statistics
} // namespace cao2
