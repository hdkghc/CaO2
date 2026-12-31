/** @file include/cao2/statistics/statistics.hpp
 *  @brief Descriptive statistics, regression and data analysis
 *  @author hdkghc
 *  @version 0.2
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

/// One-shot descriptive summary of a sample. Empty input yields all zeros.
struct Summary {
    size_t count = 0;
    double sum = 0;
    double mean = 0;
    double variance = 0;        ///< population variance (divide by n)
    double sampleVariance = 0;  ///< unbiased variance (divide by n-1)
    double stddev = 0;
    double sampleStddev = 0;
    double median = 0;
    double min = 0;
    double max = 0;
    double range = 0;
    double q1 = 0;              ///< 25th percentile (linear interpolation)
    double q3 = 0;              ///< 75th percentile (linear interpolation)
    double iqr = 0;             ///< q3 - q1
    double skewness = 0;        ///< population moment skewness
    double kurtosis = 0;        ///< excess kurtosis (normal = 0)
};
Summary summarize(const std::vector<double>& xs);

// ---- location and dispersion ----
double sum(const std::vector<double>& xs);
double mean(const std::vector<double>& xs);
double median(const std::vector<double>& xs);
double weightedMean(const std::vector<double>& xs, const std::vector<double>& weights);
double geometricMean(const std::vector<double>& xs);   ///< 0 if empty or any x <= 0
double harmonicMean(const std::vector<double>& xs);    ///< 0 if empty or any x <= 0
double variance(const std::vector<double>& xs, bool sample = false);
double stddev(const std::vector<double>& xs, bool sample = false);
double meanAbsoluteDeviation(const std::vector<double>& xs);

/// quantile with linear interpolation (R type 7), p clamped to [0,1]
double quantile(const std::vector<double>& xs, double p);
/// percentile in [0,100] (same convention as quantile)
double percentile(const std::vector<double>& xs, double pct);
/// every most-frequent value (exact comparison), ascending
std::vector<double> mode(const std::vector<double>& xs);

/// (x - mean) / stddev; zeros when stddev == 0
std::vector<double> zScores(const std::vector<double>& xs);
/// simple moving average, output size n-window+1; empty if window invalid
std::vector<double> movingAverage(const std::vector<double>& xs, size_t window);
/// 1-based ascending ranks, ties receive their average rank
std::vector<double> ranks(const std::vector<double>& xs);

// ---- dependence ----
double covariance(const std::vector<double>& xs, const std::vector<double>& ys,
                  bool sample = false);
double correlation(const std::vector<double>& xs, const std::vector<double>& ys);
double spearmanCorrelation(const std::vector<double>& xs, const std::vector<double>& ys);

// ---- regression ----
struct LinearFit { double slope = 0, intercept = 0, r2 = 0; };
LinearFit linearRegression(const std::vector<double>& xs, const std::vector<double>& ys);

/// least-squares polynomial y = c[0] + c[1] x + ... + c[degree] x^degree
struct PolynomialFit {
    std::vector<double> coefficients;  ///< ascending powers
    double r2 = 0;
    bool ok = false;
};
PolynomialFit polynomialRegression(const std::vector<double>& xs,
                                   const std::vector<double>& ys, int degree);

/// y = a * exp(b * x), requires y > 0
struct ExponentialFit { double a = 0, b = 0, r2 = 0; bool ok = false; };
ExponentialFit exponentialRegression(const std::vector<double>& xs,
                                     const std::vector<double>& ys);

/// y = a * x^b, requires x > 0 and y > 0
struct PowerFit { double a = 0, b = 0, r2 = 0; bool ok = false; };
PowerFit powerRegression(const std::vector<double>& xs, const std::vector<double>& ys);

// ---- distributions of a sample ----
/// bin counts over [min, max]; vector of doubles kept for API compatibility
std::vector<double> histogram(const std::vector<double>& xs, size_t bins);
struct Histogram {
    double min = 0, max = 0, width = 0;
    std::vector<size_t> counts;
};
Histogram histogramEx(const std::vector<double>& xs, size_t bins);

struct FrequencyTable {
    std::vector<double> values;  ///< distinct values, ascending
    std::vector<size_t> counts;
};
FrequencyTable frequencyTable(const std::vector<double>& xs);

} // namespace statistics
} // namespace cao2
#endif
